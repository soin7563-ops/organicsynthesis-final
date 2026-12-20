"""반응 중심에 금속이 다가갈 수 있는지 3차원 구조로 따진다. (가산점 4.4~4.5)

보티옥세틴 2단계는 아릴 브로마이드에 팔라듐이 끼어드는 반응으로 시작한다.
그런데 이 중간체는 브로민 바로 옆자리(오르토)에 부피가 큰 싸이오에터가 붙어
있다. 금속이 다가갈 자리가 가려져 있지 않은지 확인할 필요가 있다.

교안 4.4~4.5의 절차를 따른다. RDKit ETKDG로 저에너지 형태를 여럿 만들고
MMFF94로 다듬은 뒤, 접근 지점에서 일정 거리 안에 있는 원자를 센다. 교안은
Jmol로 그림을 그렸으나 수치 판정은 거리와 원자 수로 하므로 여기서는 RDKit만
쓴다. 외부 프로그램이 필요 없어 그대로 재현된다.

접근 지점을 두 가지로 잡는다.

  고리면 수직   팔라듐이 아릴 할라이드에 끼어들 때 실제로 다가가는 방향이다.
                이프소 탄소에서 고리면에 수직으로 3.0 A 떨어진 두 지점.
  결합 반대쪽   교안이 쓴 방향이다. 끊어질 결합의 반대편 3.0 A 지점.
                친핵체 치환을 염두에 둔 기준이라 이 반응에는 덜 맞지만,
                같은 잣대로 비교할 수 있도록 함께 잰다.

비교 대상으로 브로모벤젠을 함께 계산한다. 곁가지가 없는 가장 단순한 아릴
브로마이드이므로, 우리 중간체가 그보다 얼마나 더 막혀 있는지 알 수 있다.
"""

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

# 윈도우 콘솔의 기본 인코딩(cp949)으로는 한글 일부와 긴 줄표를 찍지 못한다.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolTransforms

RDLogger.DisableLog("rdApp.*")

PROBE_DISTANCE = 3.0   # 접근 지점을 반응 중심에서 얼마나 떨어뜨릴지 (A)
COUNT_RADIUS = 3.5     # 접근 지점 둘레 몇 A 안을 셀지
N_CONFORMERS = 30
# 에너지가 낮은 쪽에서 이만큼까지 쓴다. 더 적게 나오면 나온 만큼만 쓴다.
KEEP_CONFORMERS = 18
SEED = 42

TARGETS = [
    {
        "id": "intermediate_CBr",
        "label": "중간체의 C-Br 자리 (2단계 반응 중심)",
        "smiles": "Cc1ccc(Sc2ccccc2Br)c(C)c1",
        "halogen": "Br",
        "note": "브로민의 오르토 자리에 싸이오에터가 붙어 있다.",
    },
    {
        "id": "reference_bromobenzene",
        "label": "브로모벤젠 (곁가지 없는 기준)",
        "smiles": "Brc1ccccc1",
        "halogen": "Br",
        "note": "비교 기준. 아릴 브로마이드 가운데 가장 단순하다.",
    },
    {
        "id": "step1_aryl_iodide",
        "label": "1-아이오도-2,4-다이메틸벤젠의 C-I 자리 (1단계 반응 중심)",
        "smiles": "Cc1ccc(I)c(C)c1",
        "halogen": "I",
        "note": "아이오딘의 오르토 자리에 메틸이 하나 있다.",
    },
]


def build_conformers(smiles, n=N_CONFORMERS, seed=SEED):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = 0.5
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params)
    if not ids:
        raise ValueError(f"3차원 구조를 만들지 못했다: {smiles}")
    results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    energies = [e for _, e in results]
    return mol, list(ids), energies


def find_center(mol, halogen):
    """할로젠과 거기 붙은 방향족 탄소(이프소)를 찾는다."""
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != halogen:
            continue
        for nb in atom.GetNeighbors():
            if nb.GetIsAromatic():
                return nb.GetIdx(), atom.GetIdx()
    raise ValueError(f"{halogen}가 붙은 방향족 탄소를 찾지 못했다")


def ring_normal(mol, conf_id, ipso_idx):
    """이프소 탄소가 속한 고리의 평면에 수직인 방향을 구한다."""
    ring_info = mol.GetRingInfo()
    ring = next(r for r in ring_info.AtomRings() if ipso_idx in r)
    pos = mol.GetConformer(conf_id).GetPositions()
    pts = pos[list(ring)]
    centered = pts - pts.mean(axis=0)
    # 특이값 분해의 마지막 성분이 평면의 법선이다.
    normal = np.linalg.svd(centered)[2][-1]
    return normal / np.linalg.norm(normal)


def count_near(mol, conf_id, probe, exclude):
    """접근 지점 둘레의 원자를 센다. 반응 중심과 직접 이어진 원자는 뺀다."""
    pos = mol.GetConformer(conf_id).GetPositions()
    n_heavy, nearest, nearest_sym = 0, float("inf"), None
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        if i in exclude:
            continue
        d = float(np.linalg.norm(pos[i] - probe))
        if d < nearest:
            nearest, nearest_sym = d, atom.GetSymbol()
        if d <= COUNT_RADIUS and atom.GetAtomicNum() > 1:
            n_heavy += 1
    return n_heavy, nearest, nearest_sym


def analyse(entry):
    mol, conf_ids, energies = build_conformers(entry["smiles"])
    ipso, halo = find_center(mol, entry["halogen"])

    # 반응 중심과 직접 결합한 원자는 '가로막는 것'으로 세지 않는다.
    exclude = {ipso, halo}
    exclude |= {nb.GetIdx() for nb in mol.GetAtomWithIdx(ipso).GetNeighbors()}

    # 에너지가 낮은 형태만 쓴다. ETKDG는 겹치는 형태를 걸러내므로 요청한
    # 개수보다 적게 나올 수 있다. 실제로 쓴 개수는 conformers_used에 적는다.
    order = sorted(range(len(conf_ids)), key=lambda i: energies[i])
    keep = [conf_ids[i] for i in order[: min(KEEP_CONFORMERS, len(order))]]

    perp, back = [], []
    for cid in keep:
        pos = mol.GetConformer(cid).GetPositions()
        normal = ring_normal(mol, cid, ipso)
        # 고리면에 수직인 두 방향 가운데 더 막힌 쪽을 기록한다.
        worst = None
        for sign in (1, -1):
            probe = pos[ipso] + sign * PROBE_DISTANCE * normal
            n, d, sym = count_near(mol, cid, probe, exclude)
            if worst is None or n > worst[0]:
                worst = (n, d, sym)
        perp.append(worst)

        # 교안 방식: 끊어질 결합의 반대쪽
        direction = pos[ipso] - pos[halo]
        direction /= np.linalg.norm(direction)
        probe = pos[ipso] + PROBE_DISTANCE * direction
        back.append(count_near(mol, cid, probe, exclude))

    def summarize(rows):
        counts = [r[0] for r in rows]
        dists = [r[1] for r in rows]
        out = {
            "mean_heavy_atoms_within_3.5A": round(float(np.mean(counts)), 2),
            "max_heavy_atoms": int(max(counts)),
            "min_heavy_atoms": int(min(counts)),
            "mean_nearest_distance_A": round(float(np.mean(dists)), 2),
            "min_nearest_distance_A": round(float(min(dists)), 2),
        }
        # 접근 지점이 어떤 원자와 1 A 안쪽으로 겹치면, 그 지점은 분자 바깥의
        # 빈 공간이 아니라 분자 안이다. 그런 측정값은 뜻이 없다.
        out["probe_inside_molecule"] = out["min_nearest_distance_A"] < 1.0
        return out

    return {
        "label": entry["label"],
        "smiles": entry["smiles"],
        "note": entry["note"],
        "reaction_center_atom_index": ipso,
        "halogen_atom_index": halo,
        "conformers_generated": len(conf_ids),
        "conformers_used": len(keep),
        "perpendicular_to_ring": summarize(perp),
        "opposite_to_bond": summarize(back),
    }


def main():
    parser = argparse.ArgumentParser("accessibility_3d")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    results = {}
    print("3차원 접근성 분석")
    print(f"  형태를 최대 {N_CONFORMERS}개 만들고(ETKDG, seed {SEED}) MMFF94로 다듬은 뒤,")
    print(f"  에너지가 낮은 쪽 최대 {KEEP_CONFORMERS}개에서"
          f" 접근 지점 {PROBE_DISTANCE} A, 반경 {COUNT_RADIUS} A를 잰다.\n")

    for entry in TARGETS:
        r = analyse(entry)
        results[entry["id"]] = r
        p = r["perpendicular_to_ring"]
        b = r["opposite_to_bond"]
        print(f"{r['label']}")
        print(f"  고리면 수직  무거운 원자 평균 {p['mean_heavy_atoms_within_3.5A']:5.2f}개"
              f"   가장 가까운 원자 {p['mean_nearest_distance_A']:.2f} A")
        if b["probe_inside_molecule"]:
            print(f"  결합 반대쪽  해당 없음 — 접근 지점이 고리 안에 들어간다"
                  f" (가장 가까운 원자 {b['mean_nearest_distance_A']:.2f} A)")
        else:
            print(f"  결합 반대쪽  무거운 원자 평균 {b['mean_heavy_atoms_within_3.5A']:5.2f}개"
                  f"   가장 가까운 원자 {b['mean_nearest_distance_A']:.2f} A")
        print()

    # 기준과의 차이를 명시한다.
    inter = results["intermediate_CBr"]["perpendicular_to_ring"]
    ref = results["reference_bromobenzene"]["perpendicular_to_ring"]
    delta = inter["mean_heavy_atoms_within_3.5A"] - ref["mean_heavy_atoms_within_3.5A"]
    verdict = (
        "기준보다 가려져 있다" if delta >= 1.0
        else "기준과 비슷하게 열려 있다" if delta <= 0.5
        else "기준보다 약간 가려져 있다"
    )
    print(f"판정: 중간체의 C-Br 자리는 브로모벤젠보다 무거운 원자가 "
          f"평균 {delta:+.2f}개 많다 -> {verdict}")

    payload = {
        "analysis": "반응 중심의 3차원 접근성 (가산점 4.4~4.5)",
        "method": {
            "conformers": (
                f"RDKit ETKDG v3, seed {SEED}, 최대 {N_CONFORMERS}개 생성 후 MMFF94 최적화. "
                "겹치는 형태는 걸러지므로 실제로 나온 개수는 분자마다 다르다."
            ),
            "selection": (
                f"에너지가 낮은 쪽에서 최대 {KEEP_CONFORMERS}개. "
                "분자별 실제 개수는 각 결과의 conformers_used에 적었다."
            ),
            "probe_distance_A": PROBE_DISTANCE,
            "count_radius_A": COUNT_RADIUS,
            "excluded": "반응 중심, 할로젠, 반응 중심과 직접 결합한 원자",
            "note": (
                "교안 4.5는 끊어질 결합의 반대쪽에서 보았다. 그 예시의 반응 중심은 에폭사이드의 "
                "sp3 탄소였고, 친핵체가 뒤쪽에서 들어오므로 그 방향이 맞았다. "
                "그러나 아릴 할라이드의 반응 중심은 고리 위의 sp2 탄소여서, 결합의 반대쪽은 "
                "고리 안쪽을 가리킨다. 실제로 그 자리에서 가장 가까운 원자까지의 거리가 "
                "0.3 A 안팎으로 나와, 접근 지점이 분자 안에 들어가 있음을 확인했다. "
                "따라서 이 반응에는 고리면에 수직인 방향을 쓴다. 팔라듐이 아릴 할라이드에 "
                "끼어들 때 실제로 다가가는 방향이기도 하다. "
                "probe_inside_molecule이 true인 값은 판정에 쓰지 않는다."
            ),
        },
        "results": results,
        "comparison": {
            "intermediate_minus_bromobenzene_heavy_atoms": round(delta, 2),
            "verdict": verdict,
        },
        "run_at": datetime.now(timezone.utc).isoformat(),
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")


if __name__ == "__main__":
    main()
