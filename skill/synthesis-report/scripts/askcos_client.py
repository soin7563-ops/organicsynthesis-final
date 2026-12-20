"""ASKCOS context_recommender v2 FP 모델에 반응 조건을 질의한다.

표적 반응과 함께 대조군을 같이 돌린다. 수업 교안에 실제 출력값이 적혀 있는 반응을
같은 설정으로 돌려, 우리 실행이 교안과 같은 결과를 내는지 먼저 확인하기 위해서다.
대조군이 어긋나면 표적 반응의 수치도 믿을 수 없다.

사용법:
    python askcos_client.py --out <저장폴더> [--url http://127.0.0.1:9901]
"""

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import requests

# 수업 교안에 출력값이 적혀 있는 반응. 우리 실행과 대조한다.
CONTROLS = [
    {
        "id": "control_ccbr",
        "label": "교안 1.3절 보조예시 (CCBr + 물)",
        "smiles": "CCBr.O>>CCO",
        # 교안 값을 재현하려면 물을 '이미 아는 시약'으로 선언해야 한다.
        # reagents를 비우면 전혀 다른 후보가 1순위로 올라온다.
        "reagents": ["O"],
        "expected": {
            "top1_agents": ["CCBr (REACTANT)", "O (REACTANT)", "O amt 8.29", "O[Na] amt 1.17"],
            "top1_temperature_K": 324.79,
            "top1_score": 0.0507,
            "source": "w13 p.5",
        },
    },
    {
        "id": "control_propranolol_step1",
        "label": "교안 3.2절 프로프라놀롤 1단계",
        "smiles": "ClCC1CO1.Oc1cccc2ccccc12>>c1ccc2c(OCC3CO3)cccc2c1",
        "reagents": [],
        "expected": {
            "top1_agents": ["DMF", "물", "NaH"],
            "top1_temperature_K": 290.55,
            "top1_score": 0.01203,
            "source": "w13 p.14",
        },
    },
    {
        "id": "control_propranolol_step2",
        "label": "교안 3.2절 프로프라놀롤 2단계",
        "smiles": "CC(C)N.c1ccc2c(OCC3CO3)cccc2c1>>CC(C)NCC(O)COc1cccc2ccccc12",
        "reagents": [],
        "expected": {
            "top1_agents": ["이소프로판올"],
            "top1_temperature_K": 329.61,
            "top1_score": 0.18382,
            "source": "w13 p.14",
        },
    },
]

# 표적 물질의 경로 단계
TARGETS = [
    {
        "id": "vortioxetine_step1",
        "label": "보티옥세틴 1단계 - 아릴 싸이오에터 형성",
        "smiles": "Sc1ccccc1Br.Cc1ccc(I)c(C)c1>>Cc1ccc(Sc2ccccc2Br)c(C)c1",
        "reagents": [],
    },
    {
        "id": "vortioxetine_step2",
        "label": "보티옥세틴 2단계 - Buchwald-Hartwig C-N 커플링",
        "smiles": "C1CNCCN1.Cc1ccc(Sc2ccccc2Br)c(C)c1>>Cc1ccc(Sc2ccccc2N2CCNCC2)c(C)c1",
        "reagents": [],
    },
]


def query(url, smiles, reagents, n_conditions, timeout=600):
    resp = requests.post(
        f"{url}/api/v2/condition/FP",
        headers={"Content-Type": "application/json"},
        json={"smiles": smiles, "reagents": reagents, "n_conditions": n_conditions},
        timeout=timeout,
    )
    resp.raise_for_status()
    return resp.json()


def summarize(conditions, limit=3):
    lines = []
    for i, c in enumerate(conditions[:limit], 1):
        agents = []
        for a in c.get("agents", []):
            role = a.get("role")
            amt = a.get("amt")
            bits = [a.get("smi_or_name") or "(빈 값)"]
            if role:
                bits.append(role)
            if amt is not None:
                bits.append(f"amt {amt:.2f}")
            agents.append(" ".join(bits))
        temp_k = c.get("temperature")
        temp_c = f"{temp_k - 273.15:.2f} °C" if temp_k is not None else "온도 없음"
        lines.append(
            f"   top-{i}  {temp_k:.2f} K ({temp_c})  score {c.get('score')}\n"
            f"          성분: {' | '.join(agents)}"
        )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser("askcos_client")
    parser.add_argument("--out", required=True)
    parser.add_argument("--url", default="http://127.0.0.1:9901")
    # n_conditions는 단순히 '상위 N개를 자르는' 값이 아니라 후보 탐색 폭을 바꾼다.
    # 3으로 두면 10에서 1순위로 나오는 후보를 놓친다. 비교 가능성을 위해 10으로 고정한다.
    parser.add_argument("--n-conditions", type=int, default=10)
    parser.add_argument("--show", type=int, default=3, help="화면에 보여줄 후보 수")
    parser.add_argument("--controls-only", action="store_true")
    args = parser.parse_args()

    health = requests.get(f"{args.url}/health", timeout=30)
    health.raise_for_status()
    print(f"서비스 상태: {health.json()}\n")

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    jobs = CONTROLS if args.controls_only else CONTROLS + TARGETS
    results = {}

    for job in jobs:
        print("=" * 68)
        print(f"{job['label']}")
        print(f"  {job['smiles']}")
        conditions = query(args.url, job["smiles"], job["reagents"], args.n_conditions)
        results[job["id"]] = {
            "label": job["label"],
            "request": {
                "smiles": job["smiles"],
                "reagents": job["reagents"],
                "n_conditions": args.n_conditions,
            },
            "expected_from_course_material": job.get("expected"),
            "response": conditions,
        }
        print(summarize(conditions, args.show))
        if job.get("expected"):
            exp = job["expected"]
            target_t = exp["top1_temperature_K"]
            print(f"   [대조] 교안({exp['source']}): {target_t} K, score {exp['top1_score']}")
            # 교안 값과 같은 후보가 몇 순위에 있는지 찾는다.
            matches = [
                (i, c)
                for i, c in enumerate(conditions, 1)
                if c.get("temperature") is not None
                and abs(c["temperature"] - target_t) < 0.05
            ]
            if matches:
                rank, c = matches[0]
                print(
                    f"   [대조] 우리 top-{rank}: {c['temperature']:.2f} K, "
                    f"score {c['score']:.5f}  -> 일치"
                )
            else:
                print("   [대조] 같은 온도의 후보를 찾지 못함 -> 불일치")
        print()

    payload = {
        "model": "ASKCOS context_recommender v2 FP",
        "endpoint": "POST /api/v2/condition/FP",
        "queried_at": datetime.now(timezone.utc).isoformat(),
        "results": results,
    }
    path = out_dir / "askcos_raw.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"저장: {path}")


if __name__ == "__main__":
    main()
