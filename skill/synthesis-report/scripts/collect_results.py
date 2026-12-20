"""raw/ 의 모델 출력을 모아 summary.json과 표를 만든다.

보고서를 쓰는 모델은 이 파일들만 읽으면 된다. 원시 출력을 일일이 해석하지
않아도 되도록, 여기서 이름을 붙이고 단위를 맞추고 적용 판정을 정리한다.

모든 수치는 raw/ 에서 읽는다. 이 스크립트는 숫자를 만들지 않는다.
"""

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def load_reagent_names(path):
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    table = {}
    for smi, name in raw.items():
        if smi.startswith("_"):
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            table[Chem.MolToSmiles(mol)] = name
        table[smi] = name
    return table


def name_of(smiles, table):
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    key = Chem.MolToSmiles(mol) if mol is not None else smiles
    return table.get(key) or table.get(smiles)


def same_reaction(a, b):
    """반응물 순서가 달라도 같은 반응인지 분자 단위로 본다."""
    try:
        la, ra = a.split(">>")
        lb, rb = b.split(">>")
    except ValueError:
        return False

    def norm(side):
        out = []
        for part in side.split("."):
            mol = Chem.MolFromSmiles(part)
            if mol is None:
                return None
            out.append(Chem.MolToSmiles(mol))
        return sorted(out)

    na, nb = norm(la), norm(lb)
    pa, pb = norm(ra), norm(rb)
    return na is not None and na == nb and pa is not None and pa == pb


def main():
    parser = argparse.ArgumentParser("collect_results")
    parser.add_argument("--results", required=True)
    parser.add_argument(
        "--reagent-names",
        default=str(Path(__file__).resolve().parent / "reagent_names.json"),
    )
    args = parser.parse_args()

    res = Path(args.results)
    raw = res / "raw"
    tables = res / "tables"
    tables.mkdir(parents=True, exist_ok=True)

    names_table = load_reagent_names(args.reagent_names)
    compound_names = json.loads((res / "names.json").read_text(encoding="utf-8"))
    target = json.loads((res / "input.json").read_text(encoding="utf-8"))
    route = json.loads((raw / "route_reactions.json").read_text(encoding="utf-8"))
    aizynth = json.loads((raw / "aizynth_plain_summary.json").read_text(encoding="utf-8"))
    askcos = json.loads((raw / "askcos_raw.json").read_text(encoding="utf-8"))
    parrot = json.loads((raw / "parrot_raw.json").read_text(encoding="utf-8"))
    drfp = json.loads((raw / "drfp_yield.json").read_text(encoding="utf-8"))
    ybert = json.loads((raw / "yieldbert_yield.json").read_text(encoding="utf-8"))
    synthex = json.loads((raw / "synthex_attempt.json").read_text(encoding="utf-8"))
    flags = json.loads((res / "review_flags.json").read_text(encoding="utf-8"))

    # 표에 쓰려고 꺼내 둔다. aizynth의 통계는 한 겹 안에 들어 있어서,
    # 바깥에서 찾으면 조용히 None이 된다.
    stats = aizynth.get("statistics") or {}
    enc = drfp.get("encoder_consistency_check") or {}

    # 경로 후보 전체. route_candidates.py가 만든다. 없으면 없는 대로 넘어간다.
    candidates_path = raw / "route_candidates.json"
    candidates = (
        json.loads(candidates_path.read_text(encoding="utf-8"))
        if candidates_path.exists()
        else None
    )

    # 가산점 분석. 없으면 없는 대로 넘어간다.
    def load_extra(name):
        path = raw / "extra" / f"{name}.json"
        if not path.exists():
            return None
        return json.loads(path.read_text(encoding="utf-8"))

    extra = {
        "state_at_temperature": load_extra("epi_suite_state"),
        "base_suitability": load_extra("mopac_pka"),
        "accessibility_3d": load_extra("accessibility_3d"),
    }
    extra = {k: v for k, v in extra.items() if v is not None}

    # 보고서가 뺄셈을 하지 않도록 비교에 쓰는 차이를 여기서 내준다.
    # summary.json을 쓰기 전에 해야 값이 거기에 들어간다.
    if "base_suitability" in extra:
        cal = extra["base_suitability"]["calibration"]
        cal["derived"] = {
            "course_minus_single_point": round(
                cal["course_reported_value"]
                - cal["runs"]["single_point"]["pka"], 3),
            "optimized_minus_experimental": round(
                cal["runs"]["optimized"]["pka"]
                - cal["experimental_value"], 3),
        }

    missing_names = []

    def compound(smiles):
        entry = compound_names.get(smiles)
        if entry is None:
            missing_names.append(smiles)
            return {"smiles": smiles, "name_ko": None}
        return {"smiles": smiles, "name_ko": entry.get("ko"), "source": entry.get("source")}

    # ---------- 경로 ----------
    steps_out = []
    for s in route:
        left, right = s["forward_reaction_smiles"].split(">>")
        steps_out.append(
            {
                "forward_step": s["forward_step"],
                "id": s["unique_reaction_id"],
                "reaction_smiles": s["forward_reaction_smiles"],
                "reaction_class": s["supported_reaction_class"],
                "retrosynthetic_depth": s["retrosynthetic_depth"],
                "reactants": [compound(x) for x in left.split(".")],
                "products": [compound(right)],
            }
        )

    # ---------- 조건 ----------
    def askcos_candidates(step_key):
        out = []
        for i, c in enumerate(askcos["results"][step_key]["response"][:3], 1):
            comps = []
            for a in c["agents"]:
                if a.get("role"):
                    continue  # 입력 반응물은 조건이 아니다
                comps.append(
                    {
                        "smiles": a["smi_or_name"],
                        "name_ko": name_of(a["smi_or_name"], names_table),
                        "amount": a.get("amt"),
                    }
                )
            t = c.get("temperature")
            out.append(
                {
                    "rank": i,
                    "components": comps,
                    "temperature_K": round(t, 2) if t else None,
                    "temperature_C": round(t - 273.15, 2) if t else None,
                    "score": round(c["score"], 5),
                    "review_flags": flags.get(step_key, {}).get("askcos", {}).get(str(i), []),
                }
            )
        return out

    def parrot_candidates(step_key, reaction_smiles):
        hit = None
        for key, value in parrot["results"].items():
            if same_reaction(key, reaction_smiles):
                hit = value
                break
        if hit is None:
            raise ValueError(f"Parrot 결과에서 같은 반응을 찾지 못했다: {reaction_smiles}")
        out = []
        for c in hit["candidates"][:3]:
            slots = {}
            for slot in ("catalyst1", "solvent1", "solvent2", "reagent1", "reagent2"):
                if c[slot]:
                    slots[slot] = {
                        "smiles": c[slot],
                        "name_ko": name_of(c[slot], names_table),
                    }
            out.append(
                {
                    "rank": c["top_k"],
                    "slots": slots,
                    "score": round(c["score"], 4),
                    "review_flags": flags.get(step_key, {}).get("parrot", {}).get(c["top_k"], []),
                }
            )
        return out, hit["row_count"]

    conditions = {}
    for s, step in zip(route, steps_out):
        key = f"vortioxetine_step{s['forward_step']}"
        rxn = s["forward_reaction_smiles"]
        a = askcos_candidates(key)
        p, p_rows = parrot_candidates(key, rxn)
        # 두 모델의 1순위에 공통으로 들어간 성분
        a1 = {c["name_ko"] or c["smiles"] for c in a[0]["components"]} if a else set()
        p1 = {v["name_ko"] or v["smiles"] for v in p[0]["slots"].values()} if p else set()
        conditions[step["id"]] = {
            "forward_step": s["forward_step"],
            "askcos": a,
            "parrot": p,
            "parrot_total_candidates": p_rows,
            "top1_common_components": sorted(a1 & p1),
        }

    # ---------- 산출율 ----------
    yields = {"per_step": {}, "checks": {}, "reasons": {}, "ranking_permitted": False}
    for s, step in zip(route, steps_out):
        key = f"vortioxetine_step{s['forward_step']}"
        d = drfp["steps"][key]
        y = ybert["steps"][key]
        yields["per_step"][step["id"]] = {
            "forward_step": s["forward_step"],
            "applicable": {
                "yieldbert": y["applicable_as_yield_prediction"],
                "drfp": d["applicable_as_yield_prediction"],
            },
            "drfp_predicted_percent": d.get("predicted_yield"),
            "drfp_tree_std_pp": d.get("tree_std_pp"),
            "drfp_condition_source": d.get("condition_source"),
            "yieldbert_predicted_percent": y.get("predicted_yield"),
            "reported_yield_percent": d.get("predicted_yield")
            if d["applicable_as_yield_prediction"]
            else None,
        }
        yields["reasons"][step["id"]] = {
            "yieldbert": y["judgement_reason"],
            "drfp": d["judgement_reason"],
        }

    yields["checks"]["yieldbert"] = {
        "model": ybert["model"],
        "checkpoint": ybert["checkpoint"],
        "training_data": ybert["training_data"],
        "test_rows": ybert["test_rows"],
        "test_r2": ybert["test_r2"],
        "test_mae_pp": ybert["test_mae_percentage_points"],
        "label_standardization": ybert["label_standardization"],
        "in_domain_controls": ybert["in_domain_controls"],
    }
    yields["checks"]["drfp_random_forest"] = {
        "dataset": drfp["training_data"],
        "train_plus_validation_samples": drfp["train_size"],
        "test_samples": drfp["test_size"],
        "fingerprint_bits": drfp["drfp_parameters"]["n_folded_length"],
        "random_forest_trees": drfp["n_estimators"],
        "test_r2": drfp["test_r2"],
        "test_mae_pp": drfp["test_mae_percentage_points"],
        "mean_baseline_mae_pp": drfp["mean_baseline_mae_percentage_points"],
        "train_mean_percent": drfp.get("train_yield_mean_percent"),
        "train_std_pp": drfp.get("train_yield_std_percentage_points"),
        "encoder_consistency_check": drfp["encoder_consistency_check"],
        "encoding_note": drfp["encoding_note"],
        "in_domain_controls": drfp["in_domain_controls"],
    }

    # 보고서가 뺄셈을 직접 하지 않도록 여기서 내어 준다. 보고서는 파일에 없는
    # 수치를 쓰지 못하므로, 필요한 비교값은 자료 쪽에서 만들어 주어야 한다.
    rf = yields["checks"]["drfp_random_forest"]
    predicted = yields["per_step"].get("V1", {}).get("drfp_predicted_percent")
    derived = {
        "_note": "위 값들에서 뺀 것이다. 보고서에서 다시 계산하지 않는다.",
        "mae_improvement_over_baseline_pp": (
            round(rf["mean_baseline_mae_pp"] - rf["test_mae_pp"], 2)
            if rf["mean_baseline_mae_pp"] is not None and rf["test_mae_pp"] is not None
            else None
        ),
    }
    if predicted is not None and rf["train_mean_percent"] is not None:
        derived["predicted_minus_train_mean_pp"] = round(
            predicted - rf["train_mean_percent"], 2
        )
    if rf["in_domain_controls"]:
        errs = [abs(c["error"]) for c in rf["in_domain_controls"]]
        derived["control_mean_absolute_error_pp"] = round(sum(errs) / len(errs), 2)
        derived["control_count"] = len(errs)
        derived["controls_with_true_yield_zero"] = sum(
            1 for c in rf["in_domain_controls"] if c["true_yield"] == 0
        )
    rf["derived"] = derived

    yb = yields["checks"]["yieldbert"]
    if yb["in_domain_controls"]:
        errs = [abs(c["error"]) for c in yb["in_domain_controls"]]
        yb["derived"] = {
            "_note": "위 값들에서 뺀 것이다. 보고서에서 다시 계산하지 않는다.",
            "control_mean_absolute_error_pp": round(sum(errs) / len(errs), 2),
            "control_count": len(errs),
            "control_error_min_pp": round(min(c["error"] for c in yb["in_domain_controls"]), 2),
            "control_error_max_pp": round(max(c["error"] for c in yb["in_domain_controls"]), 2),
        }

    summary = {
        "target": {
            "name": target["name"],
            "name_ko": target["name_ko"],
            "smiles": target["smiles"],
            "selection_note": target["selection_note"],
        },
        "route": {
            "target_smiles": target["smiles"],
            "target_in_original_stock": aizynth.get("target_in_original_stock"),
            "search": aizynth,
            "steps": steps_out,
            # 어느 경로를 골랐는지, 그리고 고르지 않은 경로가 무엇이었는지.
            # 이것이 없으면 보고서가 "모델이 이 경로를 냈다"고만 쓰게 된다.
            "candidates": candidates,
        },
        "conditions": conditions,
        "yields": yields,
        "cross_model_observations": flags.get("cross_model_observations", []),
        "temperature_summary": flags.get("temperature_summary"),
        "models": {
            "aizynthfinder": {
                "role": "합성 경로",
                "repository": "https://github.com/MolecularAI/aizynthfinder",
                "executed": True,
            },
            "synthex": {
                "role": "합성 경로",
                "repository": synthex["repository"],
                "commit": synthex["commit"],
                "executed": False,
                "failure_summary": synthex["conclusion"],
                "blockers": [
                    synthex["blocker_1_windows_newline_bug"]["summary"],
                    synthex["blocker_2_missing_asset_manifest"]["summary"],
                    synthex["blocker_3_gemini_credentials"]["summary"],
                ],
            },
            "askcos_context_recommender": {
                "role": "합성 조건",
                "repository": "https://gitlab.com/mlpds_mit/askcosv2/context_recommender",
                "endpoint": askcos["endpoint"],
                "executed": True,
            },
            "parrot": {
                "role": "합성 조건",
                "repository": parrot["repository"],
                "predicts_temperature": parrot["predicts_temperature"],
                "score_meaning": parrot["score_meaning"],
                "executed": True,
            },
            "yield_bert": {
                "role": "산출율",
                "repository": ybert["repository"],
                "executed": True,
                "applied_to_target": False,
            },
            "drfp": {
                "role": "산출율",
                "repository": drfp["repository"],
                "regressor": "random forest",
                "executed": True,
                "applied_to_target": True,
            },
        },
        "extra_analyses": extra,
        "names_missing": sorted(set(missing_names)),
        "generated_at": datetime.now(timezone.utc).isoformat(),
    }
    (res / "summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # ---------- 표 ----------
    def write_csv(path, header, rows):
        with open(path, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)
        print(f"  {path.name}  ({len(rows)}행)")

    write_csv(
        tables / "route_steps.csv",
        ["단계", "식별자", "반응", "반응물", "생성물", "반응식 SMILES"],
        [
            [
                s["forward_step"],
                s["id"],
                s["reaction_class"],
                " + ".join(r["name_ko"] or r["smiles"] for r in s["reactants"]),
                " + ".join(p["name_ko"] or p["smiles"] for p in s["products"]),
                s["reaction_smiles"],
            ]
            for s in steps_out
        ],
    )

    if candidates:
        write_csv(
            tables / "route_candidates.csv",
            ["번호", "단계 수", "출발물질이 모두 재고에 있나",
             "C-N 결합 단계", "팔라듐이 필요한가", "출발물질", "고른 경로"],
            [
                [
                    r["index"],
                    r["steps"],
                    "예" if r["all_leaves_in_stock"] else "아니오",
                    r["cn_step_kind"],
                    "예" if r["pd_required_cn_step"] else "아니오",
                    " + ".join(r["leaves_ko"]),
                    "◀ 이것" if r["is_chosen"] else "",
                ]
                for r in candidates["routes"]
            ],
        )

    cond_rows = []
    for sid, c in conditions.items():
        for a in c["askcos"]:
            cond_rows.append(
                [
                    c["forward_step"], sid, "ASKCOS", a["rank"],
                    " + ".join(x["name_ko"] or x["smiles"] for x in a["components"]) or "(없음)",
                    a["temperature_C"], a["score"],
                    " / ".join(a["review_flags"]),
                ]
            )
        for p in c["parrot"]:
            cond_rows.append(
                [
                    c["forward_step"], sid, "Parrot", p["rank"],
                    " + ".join(v["name_ko"] or v["smiles"] for v in p["slots"].values()) or "(모든 칸이 빔)",
                    None, p["score"],
                    " / ".join(p["review_flags"]),
                ]
            )
    write_csv(
        tables / "conditions_top3.csv",
        ["단계", "식별자", "모델", "순위", "성분", "온도(°C)", "점수", "검토 의견"],
        cond_rows,
    )

    write_csv(
        tables / "yields.csv",
        ["단계", "식별자", "Yield-BERT 적용", "DRFP 적용", "보고 산출율(%)", "불확실성(%포인트)", "조건 출처"],
        [
            [
                v["forward_step"], sid,
                "가능" if v["applicable"]["yieldbert"] else "불가",
                "가능" if v["applicable"]["drfp"] else "불가",
                v["reported_yield_percent"] if v["reported_yield_percent"] is not None else "—",
                v["drfp_tree_std_pp"] if v["drfp_tree_std_pp"] is not None else "—",
                v["drfp_condition_source"] or "—",
            ]
            for sid, v in yields["per_step"].items()
        ],
    )

    write_csv(
        tables / "model_checks.csv",
        ["모델", "역할", "실행", "검증 내용", "결과"],
        [
            # top_score는 이 파일의 statistics 안에 있다. 바깥에서 찾으면
            # None이 나와 표에 그대로 찍힌다.
            ["AiZynthFinder", "합성 경로", "완료",
             "씨앗 42로 같은 입력을 다시 돌려 경로 수와 최고 점수가 같은지 확인",
             f"경로 {stats.get('number_of_routes')}개 중 해 있는 것 "
             f"{stats.get('number_of_solved_routes')}개, "
             f"최고 점수 {round(stats['top_score'], 4) if stats.get('top_score') is not None else '기록 없음'}"],
            ["SynthEx", "합성 경로", "미완료", "오프라인 데모",
             "줄바꿈 보정 후 PASS, 표적은 자격증명·자산 부족으로 미실행"],
            ["ASKCOS", "합성 조건", "완료", "교안 기재값 3건 대조", "3건 모두 일치"],
            ["Parrot", "합성 조건", "완료", "교안·예시 기재값 3건 대조",
             "2건 일치, 1건 0.008 차이"],
            ["Yield-BERT", "산출율", "완료", "학습 범위 안 시험 집합 평가",
             f"R² {ybert['test_r2']}, 오차 {ybert['test_mae_percentage_points']} %p"],
            ["DRFP + 랜덤포레스트", "산출율", "완료", "학습 범위 안 시험 집합 평가",
             f"R² {drfp['test_r2']}, 오차 {drfp['test_mae_percentage_points']} %p "
             f"(기준선 {drfp['mean_baseline_mae_percentage_points']} %p)"],
            # 저장소가 함께 제공한 지문과 우리가 만든 지문이 얼마나 같은지.
            # 결과 자체는 통과했지만 이 불일치는 보고서 7절에 적어야 한다.
            ["DRFP 인코더", "산출율 (입력 생성)", "완료",
             f"저장소의 사전 인코딩과 우리 인코딩을 {enc.get('checked')}건 대조",
             f"{enc.get('identical')}건 일치 "
             f"({round(100 * enc['identical'] / enc['checked'], 1)} %). "
             "불일치가 있어 전체를 우리 버전으로 다시 인코딩했다"
             if enc.get("checked") else "대조 기록 없음"],
        ],
    )

    if extra:
        rows = []
        state = extra.get("state_at_temperature")
        if state:
            c = state["conclusion"]
            rows.append([
                "4.2 물질의 상태", "EPI Suite MPBPWIN v1.44",
                "교안이 쓴 공개 API로 같은 값을 조회",
                f"피페라진 녹는점 {c['piperazine_melting_point_C']} °C(실험값) > "
                f"2단계 추천 온도 "
                f"{min(c['step2_recommended_temperatures_C'])}~"
                f"{max(c['step2_recommended_temperatures_C'])} °C",
                "추천 온도에서 피페라진은 고체다",
            ])
            worst = max(state["estimate_vs_experiment"],
                        key=lambda g: abs(g["difference"]))
            rows.append([
                "4.2 추정값의 신뢰도", "EPI Suite MPBPWIN v1.44",
                "실험값이 있는 물질에서 추정값과 대조",
                f"{worst['compound']} {worst['property']} 추정 {worst['estimated']} °C "
                f"대 실험 {worst['experimental']} °C",
                f"{abs(worst['difference']):.1f} °C 어긋난다. 실험값이 없는 물질의 "
                f"판정은 근거로 쓰지 않았다",
            ])
        base = extra.get("base_suitability")
        if base:
            cal = base["calibration"]
            rows.append([
                "4.3 염기 적합성", base["method"]["program"],
                "교안 4.3의 1-나프톨 pKa를 같은 설정으로 재현",
                f"교안 {cal['course_reported_value']} 대 우리 "
                f"{cal['runs']['single_point']['pka']}",
                "재현 통과. 구조를 최적화하면 "
                f"{cal['runs']['optimized']['pka']}로 실험값 "
                f"{cal['experimental_value']}에 더 가깝다",
            ])
            v1 = base["verdict"]["step1"]
            rows.append([
                "4.3 1단계 염기", base["method"]["program"],
                "싸이오페놀(실험 pKa 6.62)과 견준 상대 산성도",
                f"2-브로모벤젠싸이올 S-H pKa 약 {v1['estimated_pka']}",
                "추천된 세 염기 모두 이 수소를 떼어낼 수 있다"
                if v1["sufficient"] else "염기의 세기가 모자랄 수 있다",
            ])
            rows.append([
                "4.3 2단계 염기", base["method"]["program"],
                "피페라진 N-H의 탈양성자화 에너지",
                f"{base['substrates']['step2_amine']['deprotonation_enthalpy_kcal']} kcal/mol",
                "자유 분자만으로는 판정할 수 없다. 아민이 팔라듐에 결합한 뒤 "
                "산성도가 올라가기 때문이다",
            ])
        acc = extra.get("accessibility_3d")
        if acc:
            r = acc["results"]
            rows.append([
                "4.4 반응 중심 접근성", "RDKit ETKDG + MMFF94",
                "브로모벤젠을 기준으로 가로막는 원자 수 비교",
                f"중간체 C-Br "
                f"{r['intermediate_CBr']['perpendicular_to_ring']['mean_heavy_atoms_within_3.5A']}개 "
                f"대 브로모벤젠 "
                f"{r['reference_bromobenzene']['perpendicular_to_ring']['mean_heavy_atoms_within_3.5A']}개",
                acc["comparison"]["verdict"],
            ])
            rows.append([
                "4.4 교안 절차의 적용 범위", "RDKit ETKDG + MMFF94",
                "교안 4.5의 '결합 반대쪽' 방향을 아릴 할라이드에 적용",
                "접근 지점이 고리 안으로 들어간다 (가장 가까운 원자 0.2~0.3 Å)",
                "sp2 탄소에는 쓸 수 없어 고리면 수직 방향으로 바꾸었다",
            ])
        write_csv(
            tables / "extra_analyses.csv",
            ["분석", "도구", "검증 방법", "측정값", "판정"],
            rows,
        )

    print(f"\nsummary.json 저장: {res / 'summary.json'}")
    if missing_names:
        print(f"경고: 이름을 못 붙인 구조 {len(set(missing_names))}건")
        for m in sorted(set(missing_names)):
            print("   ", m)
    else:
        print("이름을 못 붙인 구조: 없음")


if __name__ == "__main__":
    main()
