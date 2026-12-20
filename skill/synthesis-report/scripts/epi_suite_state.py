"""추천된 반응 온도에서 반응물이 고체나 기체가 되지 않는지 확인한다. (가산점 4.2)

EPI Suite의 MPBPWIN으로 녹는점과 끓는점을 얻는다. 교안 4.2와 같은 방법이며,
교안이 쓴 episuite.dev의 공개 API를 그대로 쓴다. 실험값이 있으면 추정값보다
먼저 쓴다.

판정은 간단하다. 반응 온도가 녹는점보다 낮으면 그 물질은 고체이고, 끓는점보다
높으면 기체다. 고체인 반응물은 녹지 않으면 반응이 느려지고, 끓는점을 넘긴
용매는 밀폐하지 않으면 달아난다.

CAS 번호로 찾을 때는 돌아온 구조가 우리가 뜻한 물질과 같은지 대조한다. 다르면
그 번호를 버리고 구조식으로만 조회한다. 번호를 잘못 넣고 남의 물성을 가져오는
일을 막기 위한 것이다.

사용법:
    python epi_suite_state.py --results results/vortioxetine --out <결과.json>
"""

import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RDLogger.DisableLog("rdApp.*")

API = "https://episuite.dev/api/submit"
TIMEOUT = 180

# 조회할 물질. CAS는 확인용으로만 쓰고, 구조가 어긋나면 버린다.
COMPOUNDS = [
    {"id": "thiol", "label": "2-브로모벤젠싸이올",
     "smiles": "Sc1ccccc1Br", "cas": "6320-02-1", "role": "1단계 반응물"},
    {"id": "aryl_iodide", "label": "1-아이오도-2,4-다이메틸벤젠",
     "smiles": "Cc1ccc(I)c(C)c1", "cas": "4214-28-2", "role": "1단계 반응물"},
    {"id": "intermediate", "label": "(2-브로모페닐)(2,4-다이메틸페닐)설페인",
     "smiles": "Cc1ccc(Sc2ccccc2Br)c(C)c1", "cas": None,
     "role": "1단계 생성물 / 2단계 반응물"},
    {"id": "piperazine", "label": "피페라진",
     "smiles": "C1CNCCN1", "cas": "110-85-0", "role": "2단계 반응물"},
    {"id": "vortioxetine", "label": "보티옥세틴",
     "smiles": "Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1", "cas": None,
     "role": "2단계 생성물"},
    {"id": "toluene", "label": "톨루엔",
     "smiles": "Cc1ccccc1", "cas": "108-88-3", "role": "용매 (두 단계 모두)"},
    {"id": "isopropanol", "label": "이소프로판올",
     "smiles": "CC(C)O", "cas": "67-63-0", "role": "용매 (1단계 3순위)"},
    {"id": "ethylene_glycol", "label": "에틸렌글라이콜",
     "smiles": "OCCO", "cas": "107-21-1", "role": "용매 (1단계 3순위)"},
]


def canonical(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol else None


def ask(params):
    url = API + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        return json.loads(resp.read().decode("utf-8"))


def pick(section):
    """실험값이 있으면 그것을, 없으면 추정값을 쓴다."""
    if not section:
        return None, None, None
    experimental = section.get("experimentalValues") or []
    if experimental:
        v = experimental[0]
        return v.get("value"), "실험값", v.get("source")
    est = section.get("estimatedValue")
    if est and est.get("value") is not None:
        return est.get("value"), "추정값", est.get("source")
    return None, None, None


def lookup(entry):
    want = canonical(entry["smiles"])
    record = {
        "label": entry["label"],
        "smiles": entry["smiles"],
        "role": entry["role"],
        "cas_requested": entry["cas"],
        "cas_used": None,
        "cas_rejected_reason": None,
    }

    data = None
    if entry["cas"]:
        try:
            byc = ask({"cas": entry["cas"]})
            got = canonical((byc.get("chemicalProperties") or {}).get("smiles") or "")
            if got and got == want:
                record["cas_used"] = entry["cas"]
                record["name_from_database"] = (
                    byc.get("chemicalProperties") or {}).get("name")
                data = byc
            else:
                record["cas_rejected_reason"] = (
                    f"CAS {entry['cas']}로 돌아온 구조가 우리 구조와 다르다 "
                    f"(돌아온 값 {got})"
                )
        except Exception as exc:
            record["cas_rejected_reason"] = f"CAS 조회 실패: {exc}"

    if data is None:
        data = ask({"smiles": entry["smiles"]})

    mp, mp_kind, mp_src = pick(data.get("meltingPoint"))
    bp, bp_kind, bp_src = pick(data.get("boilingPoint"))
    est_mp = ((data.get("meltingPoint") or {}).get("estimatedValue") or {}).get("value")
    est_bp = ((data.get("boilingPoint") or {}).get("estimatedValue") or {}).get("value")

    record.update({
        "melting_point_C": round(mp, 1) if mp is not None else None,
        "melting_point_kind": mp_kind,
        "boiling_point_C": round(bp, 1) if bp is not None else None,
        "boiling_point_kind": bp_kind,
        "estimated_melting_point_C": round(est_mp, 1) if est_mp is not None else None,
        "estimated_boiling_point_C": round(est_bp, 1) if est_bp is not None else None,
        "source": mp_src or bp_src,
    })
    return record


def state_at(mp, bp, temperature):
    if mp is not None and temperature < mp:
        return "고체"
    if bp is not None and temperature > bp:
        return "기체"
    if mp is None and bp is None:
        return "알 수 없음"
    return "액체"


def main():
    parser = argparse.ArgumentParser("epi_suite_state")
    parser.add_argument("--results", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    summary = json.loads(
        (Path(args.results) / "summary.json").read_text(encoding="utf-8")
    )

    print("EPI Suite (MPBPWIN)로 녹는점·끓는점을 조회한다.")
    print("실험값이 있으면 추정값보다 먼저 쓴다.\n")

    properties = {}
    for entry in COMPOUNDS:
        rec = lookup(entry)
        properties[entry["id"]] = rec
        mp = rec["melting_point_C"]
        bp = rec["boiling_point_C"]
        mark = {"실험값": "실험", "추정값": "추정"}
        print(f"  {rec['label']:32s} "
              f"녹는점 {str(mp):>8s} °C ({mark.get(rec['melting_point_kind'], '?')})   "
              f"끓는점 {str(bp):>8s} °C ({mark.get(rec['boiling_point_kind'], '?')})")
        if rec["cas_rejected_reason"]:
            print(f"      주의: {rec['cas_rejected_reason']}")
        time.sleep(0.5)

    # 추정값이 실험값에서 얼마나 벗어나는지 적어 둔다.
    print("\n추정값과 실험값의 차이")
    gaps = []
    for rid, rec in properties.items():
        if rec["melting_point_kind"] != "실험값":
            continue
        gap = rec["estimated_melting_point_C"] - rec["melting_point_C"]
        gaps.append({"compound": rec["label"], "property": "녹는점",
                     "experimental": rec["melting_point_C"],
                     "estimated": rec["estimated_melting_point_C"],
                     "difference": round(gap, 1)})
        print(f"  {rec['label']:32s} 녹는점  실험 {rec['melting_point_C']:7.1f}  "
              f"추정 {rec['estimated_melting_point_C']:7.1f}  차이 {gap:+7.1f} °C")

    # 단계별 상태 판정 -----------------------------------------------------
    STEP_MEMBERS = {
        1: ["thiol", "aryl_iodide", "intermediate"],
        2: ["piperazine", "intermediate", "vortioxetine"],
    }
    assessments = []
    print("\n추천 온도에서의 상태")
    for sid, info in summary["conditions"].items():
        step_no = info["forward_step"]
        for cand in info["askcos"]:
            temp = cand["temperature_C"]
            rows = []
            for cid in STEP_MEMBERS[step_no] + ["toluene"]:
                rec = properties[cid]
                st = state_at(rec["melting_point_C"], rec["boiling_point_C"], temp)
                rows.append({
                    "compound": rec["label"],
                    "melting_point_C": rec["melting_point_C"],
                    "boiling_point_C": rec["boiling_point_C"],
                    "value_kind": rec["melting_point_kind"],
                    "state": st,
                })
            solids = [r["compound"] for r in rows if r["state"] == "고체"]
            # 추정값에 기댄 판정과 실험값에 기댄 판정을 갈라 적는다.
            solids_measured = [r["compound"] for r in rows
                               if r["state"] == "고체" and r["value_kind"] == "실험값"]
            solids_estimated = [r["compound"] for r in rows
                                if r["state"] == "고체" and r["value_kind"] != "실험값"]
            assessments.append({
                "step": step_no,
                "step_id": sid,
                "model": "ASKCOS",
                "rank": cand["rank"],
                "temperature_C": temp,
                "compounds": rows,
                "solids_at_temperature": solids,
                "solids_from_experimental_values": solids_measured,
                "solids_from_estimated_values": solids_estimated,
            })
            tag = f"{step_no}단계 {cand['rank']}순위 {temp:5.1f} °C"
            if solids_measured:
                print(f"  {tag}  -> 고체(실험값 근거): {', '.join(solids_measured)}")
            if solids_estimated:
                print(f"  {tag}  -> 고체(추정값 근거, 믿기 어려움): "
                      f"{', '.join(solids_estimated)}")
            if not solids:
                print(f"  {tag}  -> 모두 액체")

    # 결론 ------------------------------------------------------------------
    pip_mp = properties["piperazine"]["melting_point_C"]
    step2_temps = [a["temperature_C"] for a in assessments if a["step"] == 2]
    pip_solid_everywhere = all(t < pip_mp for t in step2_temps)

    worst_gap = max(gaps, key=lambda g: abs(g["difference"])) if gaps else None

    print("\n결론")
    if pip_solid_everywhere:
        print(f"  피페라진의 녹는점은 {pip_mp} °C(실험값)인데, 2단계로 추천된 온도는 "
              f"{min(step2_temps):.1f}~{max(step2_temps):.1f} °C다.")
        print(f"  세 후보 모두에서 피페라진은 고체다. 톨루엔에 녹는 양만큼만 반응에 "
              f"쓰이므로 반응이 느려진다.")
        print(f"  Buchwald-Hartwig 커플링을 보통 80~110 °C에서 하는 것과도 어긋난다.")
    if worst_gap:
        print(f"\n  다만 추정값은 믿고 쓰기 어렵다. {worst_gap['compound']}의 "
              f"{worst_gap['property']}을 EPI Suite는 {worst_gap['estimated']} °C로 "
              f"추정했는데 실험값은 {worst_gap['experimental']} °C로, "
              f"{abs(worst_gap['difference']):.1f} °C 어긋난다.")
        print(f"  따라서 실험값이 없는 물질(중간체·보티옥세틴)의 상태 판정은 "
              f"참고로만 둔다. 위 결론은 실험값이 있는 피페라진에만 기댄 것이다.")

    payload = {
        "analysis": "반응 온도에서 물질의 상태 (가산점 4.2)",
        "method": {
            "tool": "EPI Suite MPBPWIN v1.44",
            "access": "episuite.dev 공개 API (교안 4.2와 같은 경로)",
            "rule": "실험값이 있으면 추정값보다 먼저 쓴다",
            "cas_check": "CAS로 돌아온 구조를 우리 구조와 대조해 다르면 버린다",
        },
        "properties": properties,
        "estimate_vs_experiment": gaps,
        "assessments": assessments,
        "conclusion": {
            "piperazine_melting_point_C": pip_mp,
            "step2_recommended_temperatures_C": step2_temps,
            "piperazine_solid_at_all_recommended_temperatures": bool(pip_solid_everywhere),
            "statement": (
                f"피페라진의 녹는점은 {pip_mp} °C(실험값)다. 2단계로 추천된 온도는 "
                f"{min(step2_temps):.1f}~{max(step2_temps):.1f} °C이므로 세 후보 "
                f"모두에서 피페라진은 고체다. 톨루엔에 녹는 만큼만 반응에 쓰이므로 "
                f"반응 속도가 떨어진다. 이 결과는 조건 모델이 제시한 온도가 "
                f"Buchwald-Hartwig 커플링의 통상 범위(80~110 °C)보다 낮다는 "
                f"앞선 지적과 같은 방향을 가리킨다."
            ) if pip_solid_everywhere else "추천 온도에서 모든 반응물이 액체다.",
            "caveat": (
                f"추정값은 믿고 쓰기 어렵다. {worst_gap['compound']}의 "
                f"{worst_gap['property']}을 EPI Suite는 {worst_gap['estimated']} °C로 "
                f"추정했으나 실험값은 {worst_gap['experimental']} °C로 "
                f"{abs(worst_gap['difference']):.1f} °C 어긋난다. 따라서 실험값이 없는 "
                f"중간체와 보티옥세틴의 상태 판정은 근거로 삼지 않는다. 위 결론은 "
                f"실험값이 있는 피페라진에만 기댄 것이다."
            ) if worst_gap else None,
        },
        "run_at": datetime.now(timezone.utc).isoformat(),
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
