"""DRFP 지문 + 랜덤 포레스트로 산출율을 예측한다.

저장소 scripts/training/yield_prediction_az_rf.py와 같은 절차를 따르되,
세 가지를 추가한다.

  1. 인코더 일치 검증
     저장소에 들어 있는 사전 인코딩 파일(az-2048-3-true.pkl.gz)은 과거 버전의
     DRFP·RDKit으로 만들어졌다. 우리가 설치한 버전으로 같은 반응을 인코딩했을 때
     같은 지문이 나오는지 먼저 확인한다. 어긋나면 학습 데이터와 예측 입력의
     표현이 달라지므로, 전체를 우리 버전으로 다시 인코딩해 학습한다.

  2. 범위 안 대조 예측
     시험 집합의 실제 반응을 예측해 참값과 비교한다. 모델의 오차 크기를
     모르면 우리 반응의 예측값도 해석할 수 없다.

  3. 적용 판정
     반응 유형과 입력 구성이 학습 범위 안인지 단계마다 기록한다.
     판정이 '불가'면 수치를 내지 않는다.
"""

import argparse
import gzip
import json
import pickle
from datetime import datetime, timezone
from pathlib import Path
from statistics import mean

import numpy as np
from drfp import DrfpEncoder
from rdkit import Chem, RDLogger
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score

RDLogger.DisableLog("rdApp.*")

DRFP_PARAMS = dict(n_folded_length=2048, radius=3, rings=True, include_hydrogens=True)

# ASKCOS가 2단계에 제시한 조건 가운데 염기가 포함된 후보(top-3)를 쓴다.
# top-1과 top-2는 염기가 빠져 있어 학습 입력 구성과 맞지 않는다.
BINAP = "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc32)cc1"
TOLUENE = "Cc1ccccc1"
NAOTBU = "CC(C)(C)O[Na]"

STEPS = [
    {
        "id": "vortioxetine_step1",
        "label": "1단계 - 아릴 싸이오에터 형성",
        # 학습 범위 밖이라 입력을 만들지 않는다.
        "reaction_smiles": None,
        "applicable": False,
        "reason": (
            "황-탄소 결합을 만드는 반응이다. 학습 자료는 아릴 할라이드와 아민의 "
            "팔라듐 촉매 C-N 커플링만 담고 있어 반응 유형이 학습 범위 밖이다."
        ),
    },
    {
        "id": "vortioxetine_step2",
        "label": "2단계 - Buchwald-Hartwig C-N 커플링",
        "reaction_smiles": (
            "C1CNCCN1."                              # 아민 (피페라진)
            "Cc1ccc(Sc2ccccc2Br)c(C)c1."             # 아릴 브로마이드
            f"{BINAP}."                              # 리간드
            f"{TOLUENE}."                            # 용매
            f"{NAOTBU}"                              # 염기
            ">>Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1"
        ),
        "applicable": True,
        "reason": (
            "아릴 브로마이드와 이차 아민의 팔라듐 촉매 C-N 커플링으로 반응 유형이 "
            "학습 범위 안이다. 입력도 아민·아릴할라이드·리간드·용매·염기로 "
            "학습 입력과 같은 구성이다."
        ),
        "condition_source": "ASKCOS v2 FP top-3 (Pd · BINAP · NaOtBu · 톨루엔, 47.3 °C)",
    },
]


def canon(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit가 읽지 못한 SMILES: {smiles}")
    return Chem.MolToSmiles(mol)


def encode(smiles_list):
    X = DrfpEncoder.encode(list(smiles_list), **DRFP_PARAMS)
    return np.asarray(X, dtype=np.float32)


def check_encoder_consistency(split, n=50):
    """사전 인코딩된 지문과 우리 버전의 지문이 같은지 확인한다."""
    stored_X = np.asarray(split["train"]["X"], dtype=np.float32)
    smiles = list(split["train"]["smiles"])[:n]
    ours = encode(smiles)
    same = int(sum(1 for i in range(len(smiles)) if np.array_equal(ours[i], stored_X[i])))
    return {
        "checked": len(smiles),
        "identical": same,
        "all_match": same == len(smiles),
    }


def main():
    parser = argparse.ArgumentParser("drfp_yield")
    parser.add_argument(
        "--data",
        default=r"C:\Users\csb75\synth_final\models\drfp\data\az\az-2048-3-true.pkl.gz",
    )
    parser.add_argument("--out", required=True)
    parser.add_argument("--split", type=int, default=0)
    parser.add_argument("--trees", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--controls", type=int, default=5)
    args = parser.parse_args()

    with gzip.open(args.data, "rb") as f:
        data = pickle.load(f)
    split = data[args.split]

    print(f"split {args.split}: "
          f"train {len(split['train']['y'])} / "
          f"valid {len(split['valid']['y'])} / "
          f"test {len(split['test']['y'])}")

    print("\n[1] 인코더 일치 검증")
    cons = check_encoder_consistency(split)
    print(f"    {cons['checked']}건 중 {cons['identical']}건 동일"
          f"  -> {'일치' if cons['all_match'] else '불일치: 전체 재인코딩'}")

    # 어긋나면 학습 자료를 우리 버전으로 다시 인코딩한다.
    if cons["all_match"]:
        X_tr = np.concatenate((split["train"]["X"], split["valid"]["X"]))
        X_te = np.asarray(split["test"]["X"], dtype=np.float32)
        encoding_note = "저장소 사전 인코딩 사용(우리 버전과 일치 확인)"
    else:
        print("    학습·시험 자료를 우리 버전으로 다시 인코딩한다...")
        X_tr = np.concatenate(
            (encode(split["train"]["smiles"]), encode(split["valid"]["smiles"]))
        )
        X_te = encode(split["test"]["smiles"])
        encoding_note = "우리 버전으로 전체 재인코딩(사전 인코딩과 불일치)"

    y_tr = np.concatenate((split["train"]["y"], split["valid"]["y"]))
    y_te = np.asarray(split["test"]["y"], dtype=np.float32)

    print(f"\n[2] 랜덤 포레스트 학습 (나무 {args.trees}그루, seed {args.seed})")
    print(f"    학습 {len(y_tr)}건 -> 시험 {len(y_te)}건")
    model = RandomForestRegressor(n_estimators=args.trees, random_state=args.seed, n_jobs=-1)
    model.fit(X_tr, y_tr)

    y_pred = model.predict(X_te)
    r2 = float(r2_score(y_te, y_pred))
    mae = float(mean_absolute_error(y_te, y_pred))
    # 비교 기준선: 무엇을 묻든 학습 평균만 답하는 모델
    baseline = float(mean_absolute_error(y_te, np.full_like(y_te, y_tr.mean())))
    print(f"    시험 성능: R2 {r2:.4f} · 평균절대오차 {mae:.2f} %포인트")
    print(f"    기준선(학습 평균만 답할 때) 평균절대오차 {baseline:.2f} %포인트")

    print(f"\n[3] 범위 안 대조 예측 ({args.controls}건)")
    controls = []
    test_smiles = list(split["test"]["smiles"])
    for i in range(min(args.controls, len(test_smiles))):
        controls.append({
            "reaction_smiles": test_smiles[i],
            "true_yield": round(float(y_te[i]), 2),
            "predicted_yield": round(float(y_pred[i]), 2),
            "error": round(float(y_pred[i] - y_te[i]), 2),
        })
        c = controls[-1]
        print(f"    참값 {c['true_yield']:6.2f} %  예측 {c['predicted_yield']:6.2f} %"
              f"  오차 {c['error']:+6.2f}")

    print("\n[4] 표적 반응 예측")
    step_results = {}
    for step in STEPS:
        entry = {
            "label": step["label"],
            "applicable_as_yield_prediction": step["applicable"],
            "judgement_reason": step["reason"],
        }
        print(f"    {step['label']}")
        if not step["applicable"]:
            entry["predicted_yield"] = None
            print(f"      적용 불가 - {step['reason']}")
        else:
            rxn = step["reaction_smiles"]
            # 반응물·생성물이 읽히는지 먼저 확인한다.
            left, right = rxn.split(">>")
            for part in left.split("."):
                canon(part)
            canon(right)
            X_our = encode([rxn])
            pred = float(model.predict(X_our)[0])
            # 숲을 이루는 나무 1000그루가 서로 얼마나 다르게 답하는지.
            # 이 값이 크면 숲 안에서도 합의가 안 된 예측이다.
            tree_preds = np.array([t.predict(X_our)[0] for t in model.estimators_])
            tree_std = float(tree_preds.std())
            entry["reaction_smiles"] = rxn
            entry["condition_source"] = step["condition_source"]
            entry["predicted_yield"] = round(pred, 2)
            entry["tree_std_pp"] = round(tree_std, 2)
            entry["test_mae_pp"] = round(mae, 2)
            print(f"      적용 가능")
            print(f"      조건 출처: {step['condition_source']}")
            print(f"      예측 산출율: {pred:.2f} %")
            print(f"      나무 1000그루의 표준편차: {tree_std:.2f} %포인트")
            print(f"      시험 집합 평균절대오차: {mae:.2f} %포인트")
        step_results[step["id"]] = entry

    payload = {
        "model": "DRFP (2048 bit, radius 3) + RandomForestRegressor",
        "repository": "https://github.com/reymond-group/drfp",
        "training_data": "AstraZeneca ELN Buchwald-Hartwig set (data/az/az_no_rdkit.csv, 750건)",
        "drfp_parameters": DRFP_PARAMS,
        "split_index": args.split,
        "n_estimators": args.trees,
        "random_state": args.seed,
        "encoder_consistency_check": cons,
        "encoding_note": encoding_note,
        "train_size": int(len(y_tr)),
        "test_size": int(len(y_te)),
        "test_r2": round(r2, 4),
        "test_mae_percentage_points": round(mae, 2),
        "mean_baseline_mae_percentage_points": round(baseline, 2),
        # 예측값 하나만 보면 그 숫자의 무게를 가늠할 수 없다. 학습 자료가
        # 어디에 모여 있고 얼마나 흩어져 있는지를 함께 적는다.
        "train_yield_mean_percent": round(float(y_tr.mean()), 2),
        "train_yield_std_percentage_points": round(float(y_tr.std()), 2),
        "reference_values_from_course_example": {
            "source": "교수 예시 results/propranolol/summary.json",
            "train_plus_validation_samples": 577,
            "test_samples": 225,
            "mae_pp": 20.8,
            "r2": 0.2315,
            "mean_baseline_mae_pp": 26.36,
        },
        "in_domain_controls": controls,
        "steps": step_results,
        "notes": [
            "학습 입력에 온도가 들어 있지 않다. 따라서 이 모델의 예측값은 반응 온도에 반응하지 않는다.",
            "단계별 산출율을 서로 곱해 전체 산출율로 적지 않는다.",
        ],
        "run_at": datetime.now(timezone.utc).isoformat(),
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")


if __name__ == "__main__":
    main()
