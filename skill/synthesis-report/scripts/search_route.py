"""AiZynthFinder 기본 설정 경로 탐색.

기본 설정(USPTO 확장 정책 + ZINC 재고)으로 한 물질의 역합성 경로를 탐색하고,
탐색 통계와 채택 경로를 JSON으로 저장한다. 커스텀 템플릿이나 재고 보충은 하지 않는다.

사용법:
    python search_route.py --config <config.yml> --out <저장폴더> \
        --name propranolol --smiles "CC(C)NCC(O)COc1cccc2ccccc12"

여러 후보를 한 번에 돌릴 때는 --batch <후보.json>:
    [{"name": "...", "name_ko": "...", "smiles": "..."}, ...]
"""

import argparse
import json
import random
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np
from aizynthfinder.aizynthfinder import AiZynthFinder


def count_steps(route_dict):
    """경로 트리에서 반응 노드 수를 센다."""
    n = 1 if route_dict.get("type") == "reaction" else 0
    for child in route_dict.get("children", []) or []:
        n += count_steps(child)
    return n


def max_depth(route_dict, depth=0):
    """목표에서 말단까지의 최대 역합성 단계 수."""
    children = route_dict.get("children", []) or []
    if not children:
        return depth
    add = 1 if route_dict.get("type") == "reaction" else 0
    return max(max_depth(c, depth + add) for c in children)


def collect_leaves(route_dict, leaves=None):
    """말단 분자(더 쪼개지지 않는 노드)를 모은다."""
    if leaves is None:
        leaves = []
    if route_dict.get("type") == "mol" and not (route_dict.get("children") or []):
        leaves.append(
            {
                "smiles": route_dict.get("smiles"),
                "in_stock": route_dict.get("in_stock"),
            }
        )
    for child in route_dict.get("children", []) or []:
        collect_leaves(child, leaves)
    return leaves


def forward_reactions(route_dict, steps=None):
    """반응 노드를 (생성물, 반응물들) 쌍으로 모은다. 정방향 정렬은 호출부에서."""
    if steps is None:
        steps = []
    if route_dict.get("type") == "reaction":
        product = route_dict.get("_product_smiles")
        reactants = [
            c.get("smiles") for c in (route_dict.get("children") or []) if c.get("type") == "mol"
        ]
        steps.append(
            {
                "product": product,
                "reactants": reactants,
                "reaction_smiles": ".".join(r for r in reactants if r) + ">>" + (product or ""),
                "template_code": (route_dict.get("metadata") or {}).get("template_code"),
                "policy_probability": (route_dict.get("metadata") or {}).get("policy_probability"),
                "classification": (route_dict.get("metadata") or {}).get("classification"),
            }
        )
    for child in route_dict.get("children", []) or []:
        if route_dict.get("type") == "mol":
            child["_product_smiles"] = route_dict.get("smiles")
        forward_reactions(child, steps)
    return steps


def search_one(finder, name, smiles, name_ko=None, seed=42):
    """한 물질을 탐색하고 결과 dict를 돌려준다.

    AiZynthFinder는 동점 분기를 전역 난수로 고른다(mcts/node.py의 np.random.choice).
    config에 시드 설정이 없어 탐색마다 전역 난수를 직접 고정해야 재현된다.
    """
    random.seed(seed)
    np.random.seed(seed)

    finder.target_smiles = smiles
    finder.stock.reset_exclusion_list()
    target_in_stock = finder.target_mol in finder.stock

    started = time.time()
    finder.tree_search()
    finder.build_routes()
    elapsed = time.time() - started

    stats = finder.extract_statistics()
    route_dicts = [dict(d) for d in finder.routes.dicts]

    # 재고에서 완성되는 다단계(2단계 이상) 경로를 찾는다.
    solved_multistep = []
    for idx, rd in enumerate(route_dicts):
        leaves = collect_leaves(json.loads(json.dumps(rd)))
        all_in_stock = bool(leaves) and all(leaf["in_stock"] for leaf in leaves)
        steps = count_steps(rd)
        if all_in_stock and steps >= 2:
            solved_multistep.append({"index": idx, "steps": steps, "depth": max_depth(rd)})

    step_counts = [count_steps(rd) for rd in route_dicts]

    return {
        "name": name,
        "name_ko": name_ko,
        "target_smiles": smiles,
        "target_in_original_stock": bool(target_in_stock),
        "policy": "default USPTO expansion + ZINC stock (no custom templates, no catalog supplement)",
        "filter_policy": list(finder.filter_policy.selection or []),
        "aizynthfinder_version": version("aizynthfinder"),
        "rdkit_version": version("rdkit"),
        "search_limits": {
            "iterations": finder.config.search.iteration_limit,
            "seconds": finder.config.search.time_limit,
            "max_transforms": finder.config.search.max_transforms,
            "seed": seed,
        },
        "elapsed_seconds": elapsed,
        "statistics": stats,
        "exported_route_count": len(route_dicts),
        "exported_route_step_counts": step_counts,
        "min_exported_steps": min(step_counts) if step_counts else None,
        "max_exported_steps": max(step_counts) if step_counts else None,
        "stock_solved_multistep_routes": solved_multistep,
        "stock_solved_multistep_count": len(solved_multistep),
    }, route_dicts


def main():
    parser = argparse.ArgumentParser("search_route")
    parser.add_argument("--config", required=True, help="AiZynthFinder config.yml 경로")
    parser.add_argument("--out", required=True, help="결과를 저장할 폴더")
    parser.add_argument("--name", help="물질 영문 이름 (단건)")
    parser.add_argument("--smiles", help="목표 SMILES (단건)")
    parser.add_argument("--batch", help="후보 목록 JSON 파일 (여러 건)")
    parser.add_argument("--iterations", type=int, default=300)
    parser.add_argument("--time-limit", type=int, default=120, help="탐색 제한 시간(초)")
    parser.add_argument("--max-transforms", type=int, default=5, help="최대 역합성 단계 수")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--filter",
        action="store_true",
        help="USPTO 필터 정책을 켠다(비현실적 반응 제거). 기본값은 끔.",
    )
    parser.add_argument("--tag", default="plain", help="저장 파일 이름에 붙일 꼬리표")
    args = parser.parse_args()

    if args.batch:
        targets = json.loads(Path(args.batch).read_text(encoding="utf-8"))
    elif args.name and args.smiles:
        targets = [{"name": args.name, "smiles": args.smiles}]
    else:
        parser.error("--batch 또는 (--name과 --smiles)가 필요하다")

    out_root = Path(args.out)
    out_root.mkdir(parents=True, exist_ok=True)

    finder = AiZynthFinder(configfile=args.config)
    finder.expansion_policy.select("uspto")
    finder.stock.select("zinc")
    if args.filter:
        finder.filter_policy.select("uspto")
    finder.config.search.iteration_limit = args.iterations
    finder.config.search.time_limit = args.time_limit
    finder.config.search.max_transforms = args.max_transforms

    overview = []
    for target in targets:
        name = target["name"]
        print(f"\n=== {name} : {target['smiles']} ===", flush=True)
        summary, route_dicts = search_one(
            finder, name, target["smiles"], target.get("name_ko"), seed=args.seed
        )

        target_dir = out_root / name
        (target_dir / "raw").mkdir(parents=True, exist_ok=True)
        (target_dir / "raw" / f"aizynth_{args.tag}_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
        )
        (target_dir / "raw" / f"aizynth_{args.tag}_routes_all.json").write_text(
            json.dumps(route_dicts, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
        )

        st = summary["statistics"]
        line = {
            "name": name,
            "target_in_stock": summary["target_in_original_stock"],
            "is_solved": st.get("is_solved"),
            "top_route_steps": st.get("number_of_steps"),
            "routes": st.get("number_of_routes"),
            "solved_routes": st.get("number_of_solved_routes"),
            "multistep_in_stock_routes": summary["stock_solved_multistep_count"],
            "max_exported_steps": summary["max_exported_steps"],
            "seconds": round(summary["elapsed_seconds"], 1),
        }
        overview.append(line)
        print(json.dumps(line, indent=2, ensure_ascii=False), flush=True)

    (out_root / "overview.json").write_text(
        json.dumps(overview, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"\n저장 위치: {out_root}")


if __name__ == "__main__":
    main()
