"""후보 물질의 SMILES를 검증하고 아릴-질소 결합 보유 여부를 판정한다.

알려진 분자식과 대조해 SMILES 오타를 걸러내고,
Buchwald-Hartwig 역합성 절단이 가능한 구조 특징(방향족 C-N 단일결합)을 센다.

사용법:
    python check_candidates.py candidates.json
"""

import json
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

# 방향족 탄소와 3가 질소 사이의 단일결합. Buchwald-Hartwig로 만들 수 있는 결합 유형.
ARYL_N = Chem.MolFromSmarts("[c]-[NX3]")
# 아민 질소가 고리 안에 있는 경우(N-아릴 피페라진/피페리딘 등)
ARYL_N_RING = Chem.MolFromSmarts("[c]-[NX3;R]")
# 아닐린형(사슬 질소)
ARYL_NH = Chem.MolFromSmarts("[c]-[NX3;H1,H2;!$(N-C=O)]")
# 아마이드 질소(Buchwald 아마이드화 대상)
ARYL_N_AMIDE = Chem.MolFromSmarts("[c]-[NX3][CX3]=[OX1]")
# 아졸 질소의 N-아릴화. 인다졸·피라졸·이미다졸의 N이 방향족이라 [NX3]로는 안 잡힌다.
# 방향족 고리 사이를 잇는 결합은 단일결합이므로 [c]-[n]으로 구별된다.
ARYL_N_AZOLE = Chem.MolFromSmarts("[c]-[n]")


def main():
    data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    rows = []
    problems = []

    for item in data:
        name = item["name"]
        smiles = item["smiles"]
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            problems.append(f"{name}: RDKit가 SMILES를 읽지 못함 -> {smiles}")
            continue

        formula = rdMolDescriptors.CalcMolFormula(mol)
        mw = Descriptors.MolWt(mol)
        expected = item.get("formula")
        formula_ok = (expected is None) or (formula == expected)
        if not formula_ok:
            problems.append(f"{name}: 분자식 불일치 기대={expected} 계산={formula}")

        rows.append(
            {
                "name": name,
                "name_ko": item.get("name_ko", ""),
                "canonical_smiles": Chem.MolToSmiles(mol),
                "formula": formula,
                "formula_ok": formula_ok,
                "mw": round(mw, 1),
                "heavy_atoms": mol.GetNumHeavyAtoms(),
                "aryl_N_total": len(mol.GetSubstructMatches(ARYL_N)),
                "aryl_N_ring": len(mol.GetSubstructMatches(ARYL_N_RING)),
                "aryl_NH": len(mol.GetSubstructMatches(ARYL_NH)),
                "aryl_N_amide": len(mol.GetSubstructMatches(ARYL_N_AMIDE)),
                "aryl_N_azole": len(mol.GetSubstructMatches(ARYL_N_AZOLE)),
                "rings": rdMolDescriptors.CalcNumRings(mol),
            }
        )

    hdr = (
        f"{'name':14}{'formula':22}{'MW':>7}{'heavy':>7}"
        f"{'arylN':>7}{'ringN':>7}{'NH':>5}{'amide':>7}{'azole':>7}{'BH?':>6}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in sorted(rows, key=lambda x: x["mw"]):
        # BH로 만들 수 있는 결합 후보 수: 아민형 + 아졸형 (아마이드는 별도 조건)
        r["bh_bonds"] = r["aryl_N_total"] + r["aryl_N_azole"]
        mark = "" if r["formula_ok"] else "  <-- formula mismatch"
        print(
            f"{r['name']:14}{r['formula']:22}{r['mw']:>7}{r['heavy_atoms']:>7}"
            f"{r['aryl_N_total']:>7}{r['aryl_N_ring']:>7}{r['aryl_NH']:>5}"
            f"{r['aryl_N_amide']:>7}{r['aryl_N_azole']:>7}{r['bh_bonds']:>6}{mark}"
        )

    if problems:
        print("\n문제:")
        for p in problems:
            print(" -", p)
    else:
        print("\n모든 SMILES가 분자식과 일치한다.")

    out = Path(sys.argv[1]).with_name("candidates_checked.json")
    out.write_text(json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")


if __name__ == "__main__":
    main()
