"""선정한 경로를 교수 예시와 같은 형식의 결과 파일로 저장한다.

저장 전에 구조를 검증한다.
  - 모든 SMILES가 RDKit으로 읽히는가
  - 1단계 생성물이 2단계 반응물과 같은 분자인가 (정규 SMILES 대조)
  - 최종 생성물이 목표 물질과 같은 분자인가
  - 각 단계에서 이탈기를 뺀 원자가 보존되는가
검증에 실패하면 파일을 쓰지 않는다.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

# 기본 저장 위치는 저장소 루트 기준으로 정한다. 절대경로를 박아 두면 다른
# 컴퓨터에서 엉뚱한 자리에 쓰거나 아무 데도 쓰지 못한다.
# 이 파일: <루트>/skill/synthesis-report/scripts/build_route_files.py
REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT = REPO_ROOT / "results" / "vortioxetine"

TARGET = "Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1"
INTERMEDIATE = "Cc1ccc(Sc2ccccc2Br)c(C)c1"

STEPS = [
    {
        "forward_step": 1,
        "unique_reaction_id": "V2",
        "reactants": ["Sc1ccccc1Br", "Cc1ccc(I)c(C)c1"],
        "product": INTERMEDIATE,
        "supported_reaction_class": "aryl_thioether_formation_from_aryl_iodide",
        "retrosynthetic_depth": 2,
        # SMILES에서 홑 할로젠 원자는 암시적 수소 1개를 받으므로 I = HI, Br = HBr.
        "leaving_group": "I",
        "leaving_group_label": "HI",
        "note": (
            "아이오다이드가 브로마이드보다 반응성이 높아 아이오딘 자리에서만 S-아릴화가 일어나고, "
            "브로마이드는 다음 단계를 위해 남는다."
        ),
    },
    {
        "forward_step": 2,
        "unique_reaction_id": "V1",
        "reactants": ["C1CNCCN1", INTERMEDIATE],
        "product": TARGET,
        "supported_reaction_class": "buchwald_hartwig_cn_coupling",
        "retrosynthetic_depth": 1,
        "leaving_group": "Br",
        "leaving_group_label": "HBr",
        "note": (
            "전자 중성 벤젠 고리의 브로마이드이므로 금속 없이는 치환되지 않는다. "
            "팔라듐 촉매 C-N 커플링이 필요하다."
        ),
    },
]

NAMES = {
    "Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1": {
        "en": "vortioxetine",
        "ko": "보티옥세틴",
        "source": "표적 물질",
    },
    "Cc1ccc(Sc2ccccc2Br)c(C)c1": {
        "en": "(2-bromophenyl)(2,4-dimethylphenyl)sulfane",
        "ko": "(2-브로모페닐)(2,4-다이메틸페닐)설페인",
        "source": "AiZynthFinder 중간체",
    },
    "Sc1ccccc1Br": {
        "en": "2-bromobenzenethiol",
        "ko": "2-브로모벤젠싸이올",
        "source": "ZINC 재고",
    },
    "Cc1ccc(I)c(C)c1": {
        "en": "1-iodo-2,4-dimethylbenzene",
        "ko": "1-아이오도-2,4-다이메틸벤젠",
        "source": "ZINC 재고",
    },
    "C1CNCCN1": {"en": "piperazine", "ko": "피페라진", "source": "ZINC 재고"},
}


def canon(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol else None


def formula_counter(smiles_list):
    total = Counter()
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return None
        mol = Chem.AddHs(mol)
        for atom in mol.GetAtoms():
            total[atom.GetSymbol()] += 1
    return total


def main():
    parser = argparse.ArgumentParser("build_route_files")
    parser.add_argument("--out", default=str(DEFAULT_OUT),
                        help=f"결과를 쓸 폴더 (기본값: {DEFAULT_OUT})")
    args = parser.parse_args()
    out_dir = Path(args.out)

    problems = []

    # 1) 모든 SMILES가 읽히는가
    all_smiles = {TARGET, INTERMEDIATE}
    for s in STEPS:
        all_smiles.update(s["reactants"])
        all_smiles.add(s["product"])
    for smi in sorted(all_smiles):
        if canon(smi) is None:
            problems.append(f"RDKit가 읽지 못함: {smi}")

    # 2) 단계 연결: 1단계 생성물 == 2단계 반응물
    if canon(STEPS[0]["product"]) != canon(INTERMEDIATE):
        problems.append("1단계 생성물이 중간체와 다르다")
    if canon(INTERMEDIATE) not in {canon(r) for r in STEPS[1]["reactants"]}:
        problems.append("중간체가 2단계 반응물에 없다")
    if canon(STEPS[1]["product"]) != canon(TARGET):
        problems.append("2단계 생성물이 목표 물질과 다르다")

    # 3) 원자 보존: 반응물 = 생성물 + 이탈기
    for s in STEPS:
        left = formula_counter(s["reactants"])
        right = formula_counter([s["product"], s["leaving_group"]])
        if left is None or right is None:
            problems.append(f"{s['unique_reaction_id']}: 분자식 계산 실패")
        elif left != right:
            problems.append(
                f"{s['unique_reaction_id']}: 원자 불일치 "
                f"반응물={dict(sorted(left.items()))} "
                f"생성물+{s['leaving_group_label']}={dict(sorted(right.items()))}"
            )

    if problems:
        print("검증 실패. 파일을 쓰지 않는다.")
        for p in problems:
            print("  -", p)
        raise SystemExit(1)

    print("검증 통과")
    for s in STEPS:
        rxn = ".".join(s["reactants"]) + ">>" + s["product"]
        print(f"  {s['forward_step']}단계 ({s['supported_reaction_class']})")
        print(f"     {rxn}")
        print(f"     이탈기 {s['leaving_group_label']}, 원자 보존 확인")

    out_dir.mkdir(parents=True, exist_ok=True)
    # raw/ 가 없으면 아래의 route_reactions.json 쓰기가 실패한다.
    (out_dir / "raw").mkdir(exist_ok=True)
    (out_dir / "input.json").write_text(
        json.dumps(
            {
                "name": "vortioxetine",
                "name_ko": "보티옥세틴",
                "smiles": TARGET,
                "selection_note": (
                    "산출율 예측 모델 두 종이 모두 아릴 할라이드와 아민의 팔라듐 촉매 C-N 커플링으로 "
                    "학습되었으므로, 그 반응을 포함하지 않는 표적은 산출율 정보를 산출할 수 없다. "
                    "이 제약을 선정 조건으로 삼아 아릴-질소 결합을 가진 약물 8종과 대조군 1종을 "
                    "기본 설정으로 탐색하고, 팔라듐 촉매가 필요한 C-N 커플링을 포함하면서 "
                    "출발물질이 모두 확보되는 다단계 경로가 가장 많이 나온 물질을 선정했다."
                ),
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )

    route = [
        {
            "forward_step": s["forward_step"],
            "unique_reaction_id": s["unique_reaction_id"],
            "forward_reaction_smiles": ".".join(s["reactants"]) + ">>" + s["product"],
            "supported_reaction_class": s["supported_reaction_class"],
            "retrosynthetic_depth": s["retrosynthetic_depth"],
        }
        for s in STEPS
    ]
    (out_dir / "raw" / "route_reactions.json").write_text(
        json.dumps(route, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    (out_dir / "names.json").write_text(
        json.dumps(NAMES, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"\n저장: {out_dir}")


if __name__ == "__main__":
    main()
