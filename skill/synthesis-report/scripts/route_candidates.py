"""AiZynthFinder가 내놓은 경로 후보 전체를 한눈에 보이는 표로 만든다.

왜 필요한가.

AiZynthFinder는 경로를 여러 개 내놓는다. 그 가운데 하나를 골라 조건과
산출율을 예측하게 되는데, 무엇을 골랐고 왜 골랐는지가 남지 않으면 보고서가
"모델이 이 경로를 예측했다"고만 쓰게 된다. 모델이 1순위로 올린 경로가 따로
있었다면 그것은 사실과 다르다.

그래서 후보 전체를 적어 둔다. 각 경로마다 단계 수, 출발물질, 그리고 C-N
결합을 만드는 단계가 팔라듐을 정말 필요로 하는지를 함께 적는다. 마지막
항목이 중요한 까닭은 산출율 모델 두 종이 아릴 할라이드와 아민의 팔라듐 촉매
C-N 커플링으로만 학습되었기 때문이다. 아릴 플루오라이드는 팔라듐 없이도
치환되므로(SNAr) 그 반응은 학습 범위 밖이다.

사용법:
    python route_candidates.py <results/이름> --chosen 7
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from find_cn_steps import all_leaves_in_stock, classify_step, walk_reactions

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def leaf_smiles(node, acc=None):
    """출발물질. 더 쪼개지지 않는 분자 노드다."""
    if acc is None:
        acc = []
    children = node.get("children") or []
    if node.get("type") == "mol" and not children:
        acc.append(node.get("smiles"))
    for child in children:
        leaf_smiles(child, acc)
    return acc


def describe(route, names):
    steps = walk_reactions(route)
    leaves = sorted(set(s for s in leaf_smiles(route) if s))

    cn_steps = []
    for step in steps:
        verdict = classify_step(step)
        if verdict is not None:
            cn_steps.append(verdict)

    pd_needed = [c for c in cn_steps if c["needs_pd"]]
    if pd_needed:
        cn_kind = "진짜 BH (Pd 필요)"
    elif cn_steps:
        cn_kind = cn_steps[0]["kind"]
    else:
        cn_kind = "C-N 형성 단계 없음"

    return {
        "steps": len(steps),
        "leaves": leaves,
        "leaves_ko": [names.get(s, {}).get("ko") or s for s in leaves],
        "all_leaves_in_stock": all_leaves_in_stock(route),
        "cn_step_kind": cn_kind,
        "pd_required_cn_step": bool(pd_needed),
    }


def main():
    parser = argparse.ArgumentParser("route_candidates")
    parser.add_argument("results_dir")
    parser.add_argument("--tag", default="plain")
    parser.add_argument(
        "--chosen",
        type=int,
        default=None,
        help="고른 경로의 번호. 생략하면 route_reactions.json과 대조해 찾는다.",
    )
    args = parser.parse_args()

    res = Path(args.results_dir)
    raw = res / "raw"
    routes = json.loads(
        (raw / f"aizynth_{args.tag}_routes_all.json").read_text(encoding="utf-8")
    )
    names = json.loads((res / "names.json").read_text(encoding="utf-8"))

    chosen_leaves = None
    chosen_path = raw / "route_reactions.json"
    if chosen_path.exists():
        picked = json.loads(chosen_path.read_text(encoding="utf-8"))
        reactants, products = set(), set()
        for step in picked:
            left, right = step["forward_reaction_smiles"].split(">>")
            reactants.update(left.split("."))
            products.update(right.split("."))
        chosen_leaves = sorted(reactants - products)

    entries = []
    for index, route in enumerate(routes):
        info = describe(route, names)
        info["index"] = index
        matches = chosen_leaves is not None and info["leaves"] == chosen_leaves
        info["is_chosen"] = (index == args.chosen) if args.chosen is not None else matches
        info["same_starting_materials_as_chosen"] = matches
        entries.append(info)

    chosen = [e for e in entries if e["is_chosen"]]
    if len(chosen) != 1 and args.chosen is None:
        print(
            f"  주의: 고른 경로와 출발물질이 같은 후보가 {len(chosen)}개다. "
            "--chosen 으로 번호를 지정한다."
        )

    by_steps = {}
    for e in entries:
        by_steps[e["steps"]] = by_steps.get(e["steps"], 0) + 1

    applicable = [e for e in entries if e["pd_required_cn_step"]]
    snar = [e for e in entries if e["cn_step_kind"].startswith("SNAr")]

    out = {
        "analysis": "AiZynthFinder가 내놓은 경로 후보 전체",
        "exported_route_count": len(entries),
        "step_count_distribution": {str(k): v for k, v in sorted(by_steps.items())},
        "shortest_route_steps": min(e["steps"] for e in entries),
        "chosen_index": chosen[0]["index"] if chosen else None,
        "chosen_rank_among_exported": (chosen[0]["index"] + 1) if chosen else None,
        "routes_with_pd_required_cn_step": len(applicable),
        "pd_required_route_indices": [e["index"] for e in applicable],
        "snar_route_indices": [e["index"] for e in snar],
        "selection": {
            "how": (
                "모델의 순위로 고르지 않았다. 사람이 화학으로 판단해 골랐다. "
                "그 사실을 보고서에 밝힌다."
            ),
            "step_1_filter": (
                "내보낸 경로 25개 가운데 4개는 1단계 경로다. 1단계 경로에는 아릴 "
                "할라이드와 아민을 잇는 단계가 없어 산출율 모델을 적용할 수 없다. "
                "경로 길이만 보면 1단계가 짧지만, 이 프로젝트는 경로와 조건과 "
                "산출율을 모두 다루는 것이 목적이므로 2단계 경로에서 골랐다."
            ),
            "step_2_filter": (
                "2단계 경로 21개 가운데 C-N 결합 단계가 팔라듐을 정말 필요로 하는 "
                "것은 7개다. 나머지는 C-N 형성 단계가 아예 없거나, 아릴 "
                "플루오라이드를 써서 팔라듐 없이 치환되는(SNAr) 경우다."
            ),
            "step_3_choice": (
                "남은 7개 가운데 7번을 골랐다. 1단계가 아릴 아이오다이드와 싸이올을 "
                "잇는 반응이어서 싸이오에터를 만드는 가장 표준적인 조합이기 "
                "때문이다. 5번과 8번은 아릴기 공급원이 아닐린이라 싸이오에터를 "
                "만들려면 다이아조화를 따로 거쳐야 하는데 그 단계가 경로에 드러나 "
                "있지 않다. 19번은 7번과 출발물질이 같다."
            ),
            "alternatives_remain": (
                "9번, 10번, 11번도 화학적으로 성립하는 경로다. 7번을 고른 것이 "
                "유일한 답은 아니다."
            ),
        },
        "routes": entries,
    }
    (raw / "route_candidates.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    print(f"경로 후보 {len(entries)}개를 정리했다.")
    print(f"  단계 수 분포: {out['step_count_distribution']}")
    print(f"  팔라듐이 필요한 C-N 단계를 가진 경로: {len(applicable)}개 {out['pd_required_route_indices']}")
    print(f"  팔라듐 없이 치환되는(SNAr) 경로: {len(snar)}개 {out['snar_route_indices']}")
    if chosen:
        c = chosen[0]
        print(f"  고른 경로: {c['index']}번 ({c['steps']}단계) — {' + '.join(c['leaves_ko'])}")
    print(f"  -> {raw / 'route_candidates.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
