"""Yield-BERT(rxn_yields)로 산출율을 예측하고, 적용 범위를 판정한다.

이 모델의 학습 입력은 저장소 코드에 다음과 같이 고정되어 있다
(rxn_yields/data.py, generate_buchwald_hartwig_rxns).

    reactants = f"{aryl_halide}.{methylaniline}.{pd_catalyst}.{ligand}.{base}.{additive}"

여기서 methylaniline('Cc1ccc(N)cc1')과 pd_catalyst는 파이썬 상수다. 즉 학습
반응 3,955건은 모두 아민이 4-메틸아닐린 하나로 같다. 아민을 바꾼 반응은
학습 입력 구성과 다르다.

그래서 이 스크립트는 두 가지를 한다.
  1. 범위 안 대조: 학습과 같은 형식의 시험 반응을 예측해 오차를 보고한다.
     이 숫자가 있어야 '적용 불가' 판정이 실행 실패가 아니라는 것이 드러난다.
  2. 표적 반응 판정: 아민이 다르므로 적용 불가로 기록하고 수치를 내지 않는다.
"""

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import RDLogger
from sklearn.metrics import mean_absolute_error, r2_score

RDLogger.DisableLog("rdApp.*")

# 학습 입력에 고정되어 있는 성분
FIXED_AMINE = "Cc1ccc(N)cc1"  # 4-메틸아닐린

TARGET_STEP = {
    "id": "vortioxetine_step2",
    "label": "2단계 - Buchwald-Hartwig C-N 커플링",
    "amine_used": "C1CNCCN1",  # 피페라진
    "applicable": False,
    "reason": (
        "반응 유형은 학습 범위 안이다. 아릴 할라이드와 아민의 팔라듐 촉매 C-N "
        "커플링이기 때문이다. 그러나 입력 구성이 다르다. 학습 반응 3,955건은 "
        "아민이 모두 4-메틸아닐린으로 고정되어 있고, 이 값은 저장소 코드에 "
        "상수로 적혀 있다. 표적 반응의 아민은 피페라진으로, 방향족 아민이 아닌 "
        "지방족 고리 이차 아민이다. 또한 학습 입력에는 첨가제 칸이 있으나 "
        "표적 반응의 조건에는 해당 성분이 없다. 두 번째 판정 기준을 "
        "만족하지 않으므로 산출율 수치를 내지 않는다."
    ),
}


def main():
    parser = argparse.ArgumentParser("yieldbert_predict")
    parser.add_argument(
        "--repo", default=r"C:\Users\csb75\synth_final\models\rxn_yields"
    )
    parser.add_argument("--out", required=True)
    parser.add_argument("--sheet", default="FullCV_01")
    parser.add_argument("--split-at", type=int, default=2768)
    parser.add_argument("--controls", type=int, default=5)
    args = parser.parse_args()

    import sys

    sys.path.insert(0, args.repo)
    from rxn_yields.data import generate_buchwald_hartwig_rxns
    from rxnfp.models import SmilesClassificationModel

    xlsx = Path(args.repo) / "data" / "Buchwald-Hartwig" / "Dreher_and_Doyle_input_data.xlsx"
    ckpt = (
        Path(args.repo)
        / "trained_models"
        / "buchwald_hartwig"
        / f"{args.sheet}_split_{args.split_at}"
        / "checkpoint-1730-epoch-10"
    )
    print(f"자료: {xlsx.name} / 시트 {args.sheet}")
    print(f"체크포인트: {ckpt.name}")

    df = pd.read_excel(xlsx, sheet_name=args.sheet)
    df["rxn"] = generate_buchwald_hartwig_rxns(df)

    # 학습 스크립트(launch_buchwald_hartwig_training.py)가 df.iloc[:split-1]을
    # 학습에 쓴다. 논문 쪽 번호가 1부터라서 한 칸 당겨 쓴 것이다. 같은 경계를 쓴다.
    cut = args.split_at - 1
    train = df.iloc[:cut]
    test = df.iloc[cut:].reset_index(drop=True)
    print(f"반응 {len(df)}건 생성 (학습 {len(train)} / 시험 {len(test)})")

    # 학습 때 수율을 학습 집합의 평균과 표준편차로 표준화했다.
    #   train_df['labels'] = (train_df['labels'] - mean) / std
    # 따라서 모델이 내는 값은 퍼센트가 아니라 z-점수다. 되돌려야 수율이 된다.
    mean = float(train["Output"].mean())
    std = float(train["Output"].std())
    print(f"학습 집합 수율 평균 {mean:.2f} % · 표준편차 {std:.2f} %포인트")
    print("모델 출력은 z-점수이므로 '예측값 x 표준편차 + 평균'으로 되돌린다.")

    # simpletransformers는 기본적으로 입력 전처리에 프로세스를 여러 개 띄운다.
    # Windows는 프로세스를 새로 spawn하면서 저마다 torch를 다시 올리기 때문에
    # 메모리가 모자라 WinError 1455로 죽는다. 예측 건수가 적으니 끈다.
    model = SmilesClassificationModel(
        "bert",
        str(ckpt),
        num_labels=1,
        args={
            "regression": True,
            "use_multiprocessing": False,
            "use_multiprocessing_for_evaluation": False,
            "process_count": 1,
            "dataloader_num_workers": 0,
            "eval_batch_size": 8,
            "silent": True,
        },
        use_cuda=False,
    )

    # rxnfp 0.1.0의 SmilesClassificationModel은 구버전 simpletransformers를 기준으로
    # 쓰였다. 설치된 0.63.6의 predict()가 참조하는 속성 몇 개를 그 __init__이 넣지
    # 않아 AttributeError가 난다. 기본값과 같은 값으로 채워 넣는다.
    for attr, default in (("loss_fct", None), ("args_class", None)):
        if not hasattr(model, attr):
            setattr(model, attr, default)
            print(f"    (호환 보정: {attr} 기본값으로 채움)")

    print("\n[1] 범위 안 대조 예측")
    z_scores = np.asarray(model.predict(test["rxn"].tolist())[0], dtype=float)
    preds = z_scores * std + mean  # 퍼센트로 되돌린다
    truth = test["Output"].to_numpy(dtype=float)
    r2 = float(r2_score(truth, preds))
    mae = float(mean_absolute_error(truth, preds))
    print(f"    시험 {len(truth)}건: R2 {r2:.4f} · 평균절대오차 {mae:.2f} %포인트")

    controls = []
    for i in range(min(args.controls, len(truth))):
        controls.append(
            {
                "reaction_smiles": test["rxn"].iloc[i],
                "true_yield": round(float(truth[i]), 2),
                "predicted_yield": round(float(preds[i]), 2),
                "error": round(float(preds[i] - truth[i]), 2),
            }
        )
        c = controls[-1]
        print(
            f"    참값 {c['true_yield']:6.2f} %  예측 {c['predicted_yield']:6.2f} %"
            f"  오차 {c['error']:+6.2f}"
        )

    print("\n[2] 표적 반응 판정")
    print(f"    {TARGET_STEP['label']}")
    print(f"    학습 아민: {FIXED_AMINE} (고정)")
    print(f"    표적 아민: {TARGET_STEP['amine_used']}")
    print("    -> 적용 불가. 산출율 수치를 내지 않는다.")

    payload = {
        "model": "Yield-BERT (rxn_yields)",
        "repository": "https://github.com/rxn4chemistry/rxn_yields",
        "checkpoint": str(ckpt.relative_to(args.repo)),
        "training_data": (
            "Dreher & Doyle Buchwald-Hartwig HTE set "
            "(아릴 할라이드 15 x 리간드 4 x 염기 3 x 첨가제 22 = 3,955건)"
        ),
        "fixed_training_components": {
            "amine": FIXED_AMINE,
            "note": "학습 반응 전체에서 아민이 4-메틸아닐린 하나로 고정되어 있다.",
            "source": "rxn_yields/data.py, generate_buchwald_hartwig_rxns",
        },
        "evaluation_sheet": args.sheet,
        "train_rows": int(len(train)),
        "test_rows": int(len(truth)),
        "label_standardization": {
            "note": (
                "학습 때 수율을 학습 집합의 평균·표준편차로 표준화했으므로 "
                "모델 출력은 z-점수다. 퍼센트로 읽으려면 되돌려야 한다."
            ),
            "train_mean_percent": round(mean, 2),
            "train_std_percentage_points": round(std, 2),
        },
        "test_r2": round(r2, 4),
        "test_mae_percentage_points": round(mae, 2),
        "in_domain_controls": controls,
        "steps": {
            "vortioxetine_step1": {
                "label": "1단계 - 아릴 싸이오에터 형성",
                "applicable_as_yield_prediction": False,
                "judgement_reason": (
                    "황-탄소 결합을 만드는 반응으로 반응 유형이 학습 범위 밖이다."
                ),
                "predicted_yield": None,
            },
            TARGET_STEP["id"]: {
                "label": TARGET_STEP["label"],
                "applicable_as_yield_prediction": False,
                "judgement_reason": TARGET_STEP["reason"],
                "predicted_yield": None,
            },
        },
        "run_at": datetime.now(timezone.utc).isoformat(),
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")


if __name__ == "__main__":
    main()
