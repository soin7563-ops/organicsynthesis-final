"""탐색된 경로에서 아릴 C-N 결합 형성 단계(Buchwald-Hartwig형)를 찾는다.

판정 근거는 반응 전후의 구조 비교다.
  1) 반응물 중 하나가 아릴 할라이드(방향족 C-Cl/Br/I)인가
  2) 다른 반응물에 N-H가 있는가 (아민 또는 아졸 N-H)
  3) 생성물의 아릴-N 결합 수가 반응물 합보다 많은가
셋을 모두 만족하면 BH형 C-N 커플링으로 본다. 1을 뺀 2,3만 만족하면
금속 없이 일어나는 치환(SNAr)일 수 있어 따로 표시한다.

사용법:
    python find_cn_steps.py <results 폴더> --tag plain
"""

import argparse
import json
from pathlib import Path

from rdkit import Chem, RDLogger

from classify_halide import displaced_halides

RDLogger.DisableLog("rdApp.*")

ARYL_HALIDE = Chem.MolFromSmarts("[c]-[Cl,Br,I]")
ARYL_N = Chem.MolFromSmarts("[c]-[NX3]")
ARYL_N_AZOLE = Chem.MolFromSmarts("[c]-[n]")
AMINE_NH = Chem.MolFromSmarts("[NX3;H1,H2;!$(N-C=O);!$(N-S=O)]")
AZOLE_NH = Chem.MolFromSmarts("[nH]")


def count(smiles, patt):
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return 0, False
    return len(mol.GetSubstructMatches(patt)), True


def aryl_n_count(smiles):
    a, ok = count(smiles, ARYL_N)
    b, _ = count(smiles, ARYL_N_AZOLE)
    return a + b, ok


def walk_reactions(node, product=None, steps=None):
    """반응 노드를 (생성물, 반응물들)로 모은다."""
    if steps is None:
        steps = []
    if node.get("type") == "reaction":
        reactants = [
            c.get("smiles") for c in (node.get("children") or []) if c.get("type") == "mol"
        ]
        md = node.get("metadata") or {}
        steps.append(
            {
                "product": product,
                "reactants": reactants,
                "template_code": md.get("template_code"),
                "policy_probability": md.get("policy_probability"),
            }
        )
        for child in node.get("children") or []:
            walk_reactions(child, child.get("smiles"), steps)
    else:
        for child in node.get("children") or []:
            walk_reactions(child, node.get("smiles"), steps)
    return steps


def classify_step(step):
    """한 단계가 C-N 결합 형성인지 판정한다."""
    product = step["product"]
    reactants = [r for r in step["reactants"] if r]
    if not product or not reactants:
        return None

    p_arylN, p_ok = aryl_n_count(product)
    if not p_ok:
        return None

    r_arylN = 0
    has_nh = False
    for r in reactants:
        n, ok = aryl_n_count(r)
        if not ok:
            return None
        r_arylN += n
        nh1, _ = count(r, AMINE_NH)
        nh2, _ = count(r, AZOLE_NH)
        if nh1 or nh2:
            has_nh = True

    formed = p_arylN - r_arylN
    if formed <= 0:
        return None

    # 실제로 떨어져 나간 아릴 할라이드만 본다. 생성물에 남은 방관자 할로젠은 제외.
    gone = displaced_halides(reactants, product)
    has_aryl_halide = bool(gone)
    needs_pd = any(h["needs_pd"] for h in gone)
    halide_notes = [f"{h['halogen']} ({h['signature']}): {h['verdict']}" for h in gone]

    if has_aryl_halide and has_nh and needs_pd:
        kind = "진짜 BH (비활성 아릴할라이드 + N-H, Pd 필요)"
    elif has_aryl_halide and has_nh:
        kind = "SNAr (활성 아릴할라이드 + N-H, Pd 불필요)"
    elif has_nh:
        kind = "C-N 형성 (할라이드 없음)"
    else:
        kind = "C-N 형성 (N-H 없음, 기타)"

    return {
        "kind": kind,
        "needs_pd": needs_pd,
        "aryl_n_formed": formed,
        "has_aryl_halide": has_aryl_halide,
        "has_nh": has_nh,
        "halide_notes": halide_notes,
        "reaction_smiles": ".".join(reactants) + ">>" + product,
        "template_code": step["template_code"],
        "policy_probability": step["policy_probability"],
    }


def all_leaves_in_stock(node):
    if node.get("type") == "mol" and not (node.get("children") or []):
        return bool(node.get("in_stock"))
    return all(all_leaves_in_stock(c) for c in (node.get("children") or []))


def main():
    parser = argparse.ArgumentParser("find_cn_steps")
    parser.add_argument("results_dir")
    parser.add_argument("--tag", default="plain")
    args = parser.parse_args()

    root = Path(args.results_dir)
    report = []

    for target_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        routes_file = target_dir / "raw" / f"aizynth_{args.tag}_routes_all.json"
        if not routes_file.exists():
            continue
        routes = json.loads(routes_file.read_text(encoding="utf-8"))

        hits = []
        for idx, route in enumerate(routes):
            steps = walk_reactions(route, route.get("smiles"))
            in_stock = all_leaves_in_stock(route)
            found = []
            for s in steps:
                c = classify_step(s)
                if c:
                    found.append(c)
            if found:
                hits.append(
                    {
                        "route_index": idx,
                        "total_steps": len(steps),
                        "all_leaves_in_stock": in_stock,
                        "cn_steps": found,
                    }
                )

        snar_only = [h for h in hits if any("SNAr" in c["kind"] for c in h["cn_steps"])]
        bh_ready = [
            h
            for h in hits
            if h["all_leaves_in_stock"]
            and h["total_steps"] >= 2
            and any(c["needs_pd"] for c in h["cn_steps"])
        ]
        # 진짜 BH 단계와 적용 불가 단계가 한 경로에 섞인 경우 = 보고서에 가장 좋은 그림
        mixed = [
            h
            for h in bh_ready
            if h["total_steps"] > sum(1 for c in h["cn_steps"] if c["needs_pd"])
        ]
        report.append(
            {
                "name": target_dir.name,
                "routes_examined": len(routes),
                "routes_with_cn_step": len(hits),
                "routes_with_snar": len(snar_only),
                "routes_real_bh_multistep_in_stock": len(bh_ready),
                "routes_mixed_bh_and_other": len(mixed),
                "best": (mixed or bh_ready or hits or [None])[0],
            }
        )

    hdr = f"{'name':14}{'routes':>7}{'C-N':>6}{'SNAr':>6}{'진짜BH':>8}{'혼합':>6}"
    print(hdr)
    print("-" * 50)
    for r in report:
        print(
            f"{r['name']:14}{r['routes_examined']:>7}{r['routes_with_cn_step']:>6}"
            f"{r['routes_with_snar']:>6}{r['routes_real_bh_multistep_in_stock']:>8}"
            f"{r['routes_mixed_bh_and_other']:>6}"
        )

    out = root / f"cn_analysis_{args.tag}.json"
    out.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")


if __name__ == "__main__":
    main()
