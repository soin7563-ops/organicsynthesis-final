"""Parrot으로 반응 조건을 예측한다.

저장소의 inference.py와 같은 절차를 따르되 두 가지를 바꾼다.

  1. pandarallel을 쓰지 않는다.
     저장소 inference.py는 입력 정규화에 pandarallel(멀티프로세싱)을 쓴다.
     README가 Linux에서만 시험했다고 밝히고 있고, Windows에서는 프로세스를
     spawn 방식으로 새로 띄우면서 문제가 생긴다. 입력이 세 건뿐이라 병렬화할
     이유도 없어 그냥 순차로 처리한다. 결과값에는 영향이 없다.

  2. 대조군을 함께 돌린다.
     교안과 교수 예시에 실제 출력값이 적힌 반응을 같이 넣어, 우리 실행이
     같은 값을 내는지 먼저 확인한다.

저장소 클론은 건드리지 않는다. 경로는 work/parrot_config.yaml에서 읽는다.
"""

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import torch
import yaml

# 교안·교수 예시에 출력값이 적혀 있는 반응
CONTROLS = {
    "CCBr.O>>CCO": {
        "label": "교안 1.4절 보조예시 (CCBr + 물)",
        "source": "w13 p.6",
        "expected_top1": {"solvent1": "O", "reagent1": "[Na+].[OH-]"},
        "expected_score": -0.7926,
        "expected_rows": 15,
    },
    "ClCC1CO1.Oc1cccc2ccccc12>>c1ccc2c(OCC3CO3)cccc2c1": {
        "label": "교수 예시 프로프라놀롤 1단계",
        "source": "summary.json conditions.U2.parrot",
        "expected_top1": {"solvent1": "O", "reagent1": "[Na+].[OH-]"},
        "expected_score": -1.586,
    },
    "CC(C)N.c1ccc2c(OCC3CO3)cccc2c1>>CC(C)NCC(O)COc1cccc2ccccc12": {
        "label": "교수 예시 프로프라놀롤 2단계",
        "source": "summary.json conditions.U1.parrot",
        "expected_top1": {"solvent1": "CC(C)O"},
        "expected_score": -0.7318,
    },
}

TARGETS = {
    "Sc1ccccc1Br.Cc1ccc(I)c(C)c1>>Cc1ccc(Sc2ccccc2Br)c(C)c1":
        "보티옥세틴 1단계 - 아릴 싸이오에터 형성",
    "C1CNCCN1.Cc1ccc(Sc2ccccc2Br)c(C)c1>>Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1":
        "보티옥세틴 2단계 - Buchwald-Hartwig C-N 커플링",
}


def main():
    parser = argparse.ArgumentParser("parrot_run")
    parser.add_argument("--repo", default=r"C:\Users\csb75\synth_final\models\Parrot")
    parser.add_argument("--config", default=r"C:\Users\csb75\synth_final\work\parrot_config.yaml")
    parser.add_argument("--input", default=r"C:\Users\csb75\synth_final\work\parrot_input.txt")
    parser.add_argument("--out-csv", required=True)
    parser.add_argument("--out-json", required=True)
    parser.add_argument("--batch-size", type=int, default=1)
    args = parser.parse_args()

    torch.multiprocessing.set_sharing_strategy("file_system")
    sys.path.insert(0, args.repo)

    from models.parrot_model import ParrotConditionPredictionModel
    from models.utils import caonicalize_rxn_smiles, get_output_results, inference_load

    config = yaml.load(open(args.config, "r", encoding="utf-8"), Loader=yaml.FullLoader)
    model_args = config["model_args"]
    dataset_args = config["dataset_args"]
    model_args["use_temperature"] = dataset_args["use_temperature"]
    print(f"온도 예측: {model_args['use_temperature']}")

    condition_label_mapping = inference_load(**dataset_args)
    model_args["decoder_args"].update(
        {
            "tgt_vocab_size": len(condition_label_mapping[0]),
            "condition_label_mapping": condition_label_mapping,
        }
    )
    print(f"조건 라벨 수: {len(condition_label_mapping[0])}")

    model = ParrotConditionPredictionModel(
        "bert",
        model_args["best_model_dir"],
        args=model_args,
        use_cuda=False,
        cuda_device=-1,
    )

    rxns = [x.strip() for x in Path(args.input).read_text(encoding="utf-8").splitlines() if x.strip()]
    n_label = 8 if model_args["use_temperature"] else 7
    test_df = pd.DataFrame({"text": rxns, "labels": [[0] * n_label] * len(rxns)})

    # 저장소는 여기서 parallel_apply를 쓴다. 순차 처리로 바꾼다.
    test_df["text"] = test_df.text.apply(caonicalize_rxn_smiles)
    dropped = test_df["text"].eq("").sum()
    if dropped:
        print(f"읽지 못해 제외된 반응: {dropped}건")
    test_df = test_df.loc[test_df["text"] != ""].reset_index(drop=True)
    print(f"추론할 반응: {len(test_df)}건\n")

    beam = config["inference_args"]["beam"]
    pred_conditions, pred_temperatures = model.condition_beam_search(
        test_df,
        output_dir=model_args["best_model_dir"],
        beam=beam,
        test_batch_size=args.batch_size,
        calculate_topk_accuracy=False,
    )

    out_df = get_output_results(test_df.text.tolist(), pred_conditions, pred_temperatures)
    out_df = out_df.round(4)
    Path(args.out_csv).parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.out_csv, index=False, encoding="utf-8")

    # 반응별로 결과를 묶는다. rxn_smiles 칸은 각 묶음의 첫 행에만 들어 있다.
    grouped, current = {}, None
    for _, row in out_df.iterrows():
        if row["rxn_smiles"]:
            current = row["rxn_smiles"]
            grouped[current] = []
        grouped[current].append(
            {
                "top_k": row["top-k"],
                "catalyst1": row["catalyst1"] or None,
                "solvent1": row["solvent1"] or None,
                "solvent2": row["solvent2"] or None,
                "reagent1": row["reagent1"] or None,
                "reagent2": row["reagent2"] or None,
                "score": float(row["scores"]),
            }
        )

    results = {}
    for rxn, rows in grouped.items():
        # 입력은 정규화되어 돌아오므로 원문과 정확히 같지 않을 수 있다.
        ctrl = CONTROLS.get(rxn)
        label = TARGETS.get(rxn) or (ctrl["label"] if ctrl else "(대조표에 없는 반응)")
        entry = {"label": label, "row_count": len(rows), "candidates": rows}

        print("=" * 68)
        print(f"{label}\n  {rxn}\n  후보 {len(rows)}행")
        for r in rows[:3]:
            slots = " · ".join(
                f"{k} {v}" for k, v in r.items()
                if k not in ("top_k", "score") and v
            )
            print(f"   {r['top_k']}  score {r['score']:>9.4f}  | {slots or '(모든 칸이 빔)'}")

        if ctrl:
            entry["expected"] = ctrl
            got = rows[0]["score"] if rows else None
            exp = ctrl["expected_score"]
            match_score = got is not None and abs(got - exp) < 0.005
            slots_ok = all(
                (rows[0].get(k) == v) for k, v in ctrl["expected_top1"].items()
            ) if rows else False
            entry["control_check"] = {
                "expected_score": exp,
                "observed_score": got,
                "score_matches": bool(match_score),
                "top1_slots_match": bool(slots_ok),
            }
            if "expected_rows" in ctrl:
                entry["control_check"]["expected_rows"] = ctrl["expected_rows"]
                entry["control_check"]["rows_match"] = len(rows) == ctrl["expected_rows"]
            print(f"   [대조] 기대({ctrl['source']}) score {exp}  -> 관측 {got}"
                  f"  {'일치' if match_score else '불일치'}")
            print(f"   [대조] 1순위 성분 {'일치' if slots_ok else '불일치'}")
        results[rxn] = entry
        print()

    payload = {
        "model": "Parrot (USPTO condition, enhance checkpoint)",
        "repository": "https://github.com/wangxr0526/Parrot",
        "checkpoint": model_args["best_model_dir"],
        "config": args.config,
        "predicts_temperature": bool(model_args["use_temperature"]),
        "beam_widths": beam,
        "score_meaning": "빔서치 순위 점수(로그 확률). 수율이나 성공 확률이 아니며 ASKCOS score와 비교하지 않는다.",
        "results": results,
        "run_at": datetime.now(timezone.utc).isoformat(),
    }
    Path(args.out_json).write_text(
        json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"저장: {args.out_csv}\n저장: {args.out_json}")


if __name__ == "__main__":
    main()
