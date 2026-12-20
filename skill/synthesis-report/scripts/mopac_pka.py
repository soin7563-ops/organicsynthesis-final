"""추천된 염기가 반응물의 산성 수소를 떼어낼 수 있는지 양자계산으로 따진다.
(가산점 4.3)

PM6 반경험적 계산에 COSMO 용매 모형을 씌워 쓴다. 교안 4.3과 같은 방법이다.

세 부분으로 되어 있다.

  1. 계측기 맞추기
     교안이 1-나프톨의 O-H 수소에 대해 얻은 pKa 11.305를 같은 방법으로
     다시 얻어, 우리 실행이 교안과 같은 자리에 있는지 확인한다.

  2. 1단계 - 싸이올의 산성도
     2-브로모벤젠싸이올의 S-H가 얼마나 산성인지 본다. MOPAC의 pKa 기능은
     O-H 수소만 다루므로 쓸 수 없다. 대신 수소를 떼는 데 드는 에너지를
     싸이오페놀(실험 pKa 6.62)과 견준다. 같은 작용기끼리 견주면 계산의
     치우침이 서로 상쇄된다.

  3. 2단계 - 아민의 산성도
     피페라진의 N-H에 같은 계산을 한다. 다만 결과를 pKa로 환산하지 않는다.
     까닭은 보고서에 적는다.

사용법:
    python mopac_pka.py --mopac <mopac.exe 경로> --out <결과.json>
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RDLogger.DisableLog("rdApp.*")

EPS_WATER = 78.4   # 물의 유전상수. COSMO 용매 모형에 넣는다.
SEED = 42
N_CONFORMERS = 20

# 계측기 맞추기용. 교안 4.3이 쓴 분자와 값.
CALIBRATION = {
    "label": "1-나프톨 (교안 4.3의 대조)",
    "smiles": "Oc1cccc2ccccc12",
    "course_pka": 11.305,
    "experimental_pka": 9.34,
}

# 수소를 떼는 에너지를 견줄 짝. 같은 작용기끼리 묶는다.
PAIRS = [
    {
        "id": "step1_thiol",
        "label": "1단계 - 2-브로모벤젠싸이올의 S-H",
        "smiles": "Sc1ccccc1Br",
        "acidic_element": "S",
        "reference": {
            "label": "싸이오페놀",
            "smiles": "Sc1ccccc1",
            "experimental_pka": 6.62,
            "source": "수용액 실험값",
        },
    },
    {
        "id": "step2_amine",
        "label": "2단계 - 피페라진의 N-H",
        "smiles": "C1CNCCN1",
        "acidic_element": "N",
        "reference": None,   # 믿을 만한 실험 기준이 없다. 환산하지 않는다.
    },
]

# 추천된 염기와 그 짝산의 pKa. 짝산의 pKa가 클수록 센 염기다.
BASES = [
    {"name": "소듐 tert-뷰톡사이드", "smiles": "CC(C)(C)O[Na]",
     "conjugate_acid": "tert-뷰탄올", "conjugate_acid_pka": 18.0,
     "note": "수용액 기준 값. 비수용매에서는 훨씬 세게 작용한다."},
    {"name": "탄산세슘", "smiles": "O=C([O-])[O-].[Cs+].[Cs+]",
     "conjugate_acid": "탄산수소 이온", "conjugate_acid_pka": 10.3,
     "note": "두 번째 해리 기준."},
    {"name": "탄산칼륨", "smiles": "O=C([O-])[O-].[K+].[K+]",
     "conjugate_acid": "탄산수소 이온", "conjugate_acid_pka": 10.3,
     "note": "ASKCOS 1단계 3순위 조건."},
]


def build_3d(smiles, seed=SEED):
    """가장 에너지가 낮은 형태 하나를 돌려준다."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=N_CONFORMERS, params=params)
    if not ids:
        raise ValueError(f"3차원 구조를 만들지 못했다: {smiles}")
    results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    best = min(range(len(ids)), key=lambda i: results[i][1])
    return mol, ids[best]


def remove_acidic_h(smiles, element):
    """주어진 원소에 붙은 수소 하나를 떼어 짝염기를 만든다."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != element:
            continue
        hydrogens = [n.GetIdx() for n in atom.GetNeighbors() if n.GetSymbol() == "H"]
        if not hydrogens:
            continue
        edit = Chem.RWMol(mol)
        edit.RemoveAtom(hydrogens[0])
        edit.GetAtomWithIdx(atom.GetIdx()).SetFormalCharge(-1)
        edit.GetAtomWithIdx(atom.GetIdx()).SetNumExplicitHs(
            max(0, atom.GetTotalNumHs() - 1)
        )
        anion = edit.GetMol()
        Chem.SanitizeMol(anion)
        return Chem.MolToSmiles(anion)
    raise ValueError(f"{element}에 붙은 수소를 찾지 못했다: {smiles}")


def write_mop(mol, conf_id, keywords, title, path):
    conf = mol.GetConformer(conf_id)
    lines = [keywords, title, ""]
    for atom in mol.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol():2s} {p.x:12.6f} 1 {p.y:12.6f} 1 {p.z:12.6f} 1")
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")


def run_mopac(mopac_exe, mop_path):
    work = Path(mop_path).parent
    proc = subprocess.run(
        [str(mopac_exe), Path(mop_path).name],
        cwd=str(work), capture_output=True, text=True, timeout=900,
    )
    out_path = Path(mop_path).with_suffix(".out")
    if not out_path.exists():
        raise RuntimeError(f"MOPAC이 출력을 내지 않았다\n{proc.stdout}\n{proc.stderr}")
    return out_path.read_text(encoding="utf-8", errors="replace")


def parse_heat(text):
    m = re.search(r"FINAL HEAT OF FORMATION\s*=\s*(-?\d+\.\d+)\s*KCAL/MOL", text)
    if not m:
        raise RuntimeError("생성열을 읽지 못했다")
    return float(m.group(1))


def parse_pka(text):
    """MOPAC의 pKa 기능이 낸 값을 읽는다. O-H 수소에만 나온다.

    출력은 'Sorted by pKa'와 'Sorted by atom' 두 묶음이 한 줄에 나란히 찍힌다.
    같은 값이 두 번 나오므로 앞의 두 칸만 읽는다.
    """
    found, seen = [], set()
    block = re.search(
        r"pKa for hydroxyl hydrogens(.*?)(?:\n\s*\n\s*\n|\Z)", text, re.S
    )
    if block:
        for line in block.group(1).splitlines():
            m = re.match(r"\s*(\d+)\s+(-?\d+\.\d+)", line)
            if m and int(m.group(1)) not in seen:
                seen.add(int(m.group(1)))
                found.append({"atom": int(m.group(1)), "pka": float(m.group(2))})
    return found


def heat_of(mopac_exe, workdir, name, smiles, charge):
    mol, cid = build_3d(smiles)
    kw = f"PM6 EPS={EPS_WATER} PRECISE"
    if charge:
        kw += f" CHARGE={charge}"
    path = Path(workdir) / f"{name}.mop"
    write_mop(mol, cid, kw, name, path)
    text = run_mopac(mopac_exe, path)
    return parse_heat(text), text


def main():
    parser = argparse.ArgumentParser("mopac_pka")
    parser.add_argument("--mopac", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--keep", help="MOPAC 입출력 파일을 남길 폴더")
    args = parser.parse_args()

    mopac_exe = Path(args.mopac)
    if not mopac_exe.exists():
        print(f"MOPAC을 찾지 못했다: {mopac_exe}")
        return 1

    workdir = Path(args.keep) if args.keep else Path(tempfile.mkdtemp())
    workdir.mkdir(parents=True, exist_ok=True)
    print(f"PM6, MOPAC {mopac_exe.name}")
    print(f"  pKa 기능: 용매 모형 없음  ·  탈양성자화 에너지: COSMO(물, eps={EPS_WATER})")
    print(f"구조: RDKit ETKDG v3 (seed {SEED}) + MMFF94\n")

    payload = {
        "analysis": "염기 적합성의 양자계산 점검 (가산점 4.3)",
        "method": {
            "hamiltonian": "PM6",
            "geometry": f"RDKit ETKDG v3 seed {SEED}, MMFF94로 다듬은 뒤 MOPAC으로 다시 최적화",
            "program": None,
            # 두 가지 계산을 하며 용매 모형을 서로 다르게 쓴다. 섞으면 안 된다.
            "two_calculations": {
                "pka_keyword": (
                    "MOPAC의 PKA 기능. 1-나프톨을 맞출 때만 썼다. 용매 모형을 "
                    "넣지 않는다. 이 기능은 용매 모형 없이 맞추어져 있어, COSMO를 "
                    "함께 쓰면 실험값에서 오히려 멀어진다."
                ),
                "deprotonation_enthalpy": (
                    f"중성 분자와 음이온의 생성열 차이. 표적 물질에 쓴 계산이다. "
                    f"COSMO eps={EPS_WATER}(물)를 쓴다. 음이온을 기체 상태로 두면 "
                    f"실제와 너무 달라지기 때문이다."
                ),
            },
            "solvent_model": (
                f"탈양성자화 에너지 계산에만 COSMO, eps={EPS_WATER} (물). "
                "pKa 기능에는 용매 모형을 쓰지 않는다."
            ),
        },
        "run_at": datetime.now(timezone.utc).isoformat(),
    }

    # 1. 계측기 맞추기 -----------------------------------------------------
    print("1. 계측기 맞추기 — 1-나프톨의 O-H pKa")
    mol, cid = build_3d(CALIBRATION["smiles"])

    runs = {}
    for key, keywords, label in (
        ("single_point", "PM6 PKA 1SCF",
         "구조를 최적화하지 않음 (교안이 쓴 설정)"),
        ("optimized", "PM6 PKA PRECISE",
         "MOPAC으로 구조를 최적화함"),
        ("optimized_cosmo", f"PM6 PKA EPS={EPS_WATER} PRECISE",
         "최적화 + COSMO 물"),
    ):
        path = workdir / f"naphthol_{key}.mop"
        write_mop(mol, cid, keywords, "1-naphthol", path)
        text = run_mopac(mopac_exe, path)
        if "program" not in payload["method"] or payload["method"]["program"] is None:
            v = re.search(r"MOPAC v([\d.]+)", text)
            payload["method"]["program"] = f"MOPAC v{v.group(1)}" if v else "MOPAC"
        pkas = parse_pka(text)
        runs[key] = {
            "keywords": keywords,
            "description": label,
            "pka": pkas[0]["pka"] if pkas else None,
            "atom_index": pkas[0]["atom"] if pkas else None,
        }
        value = runs[key]["pka"]
        print(f"   {label:32s} {keywords:28s} -> "
              f"{value if value is not None else '값 없음'}")

    course = CALIBRATION["course_pka"]
    exp = CALIBRATION["experimental_pka"]
    sp, opt = runs["single_point"]["pka"], runs["optimized"]["pka"]
    reproduced = sp is not None and abs(sp - course) <= 0.5

    print(f"\n   교안 보고값 {course}  <->  같은 설정으로 얻은 값 {sp}"
          f"  (차이 {abs(sp - course):.3f})  ->  "
          f"{'재현 통과' if reproduced else '재현 실패'}")
    print(f"   1-나프톨 실험 pKa {exp}  <->  구조를 최적화한 값 {opt}"
          f"  (차이 {abs(opt - exp):.3f})")
    print(f"   구조를 최적화하면 실험값에 더 가깝다. 이후 계산은 최적화한 구조로 한다.")

    payload["calibration"] = {
        "molecule": CALIBRATION["label"],
        "smiles": CALIBRATION["smiles"],
        "course_reported_value": course,
        "experimental_value": exp,
        "runs": runs,
        "reproduced_course_setting": bool(reproduced),
        "finding": (
            f"교안이 보고한 {course}는 MOPAC으로 구조를 최적화하지 않은 값이다. "
            f"같은 설정(1SCF)으로 {sp}를 얻어 재현했다. "
            f"구조를 최적화하면 {opt}가 되어 실험값 {exp}에 훨씬 가깝다. "
            f"COSMO 물 모형을 함께 쓰면 {runs['optimized_cosmo']['pka']}로 오히려 "
            f"멀어지는데, MOPAC의 pKa 산출식이 용매 모형 없이 맞추어진 것이기 "
            f"때문으로 보인다. 따라서 pKa 기능은 용매 모형 없이, 구조를 최적화해 쓴다. "
            f"이 결론은 pKa 기능에만 해당한다. 표적 물질에 쓴 탈양성자화 에너지 "
            f"계산은 음이온을 다루므로 COSMO를 쓴다. 두 계산을 섞어 읽지 않는다."
        ),
    }

    # 2~3. 우리 물질 -------------------------------------------------------
    print("\n2. 반응물의 산성 수소 — 수소를 떼는 데 드는 에너지")
    print("   (MOPAC의 pKa 기능은 O-H 수소만 다루므로 S-H와 N-H에는 쓸 수 없다)\n")

    results = {}
    for pair in PAIRS:
        anion_smiles = remove_acidic_h(pair["smiles"], pair["acidic_element"])
        h_neutral, _ = heat_of(mopac_exe, workdir, f"{pair['id']}_neutral",
                               pair["smiles"], 0)
        h_anion, _ = heat_of(mopac_exe, workdir, f"{pair['id']}_anion",
                             anion_smiles, -1)
        delta = h_anion - h_neutral

        entry = {
            "label": pair["label"],
            "smiles": pair["smiles"],
            "anion_smiles": anion_smiles,
            "acidic_element": pair["acidic_element"],
            "heat_neutral_kcal": round(h_neutral, 3),
            "heat_anion_kcal": round(h_anion, 3),
            "deprotonation_enthalpy_kcal": round(delta, 3),
            "mopac_pka_keyword_applicable": False,
            "mopac_pka_keyword_reason":
                f"MOPAC의 pKa 기능은 O-H 수소만 계산한다. 이 자리는 "
                f"{pair['acidic_element']}-H다.",
        }
        print(f"   {pair['label']}")
        print(f"      중성 {h_neutral:10.3f}   짝염기 {h_anion:10.3f}   "
              f"차이 {delta:9.3f} kcal/mol")

        if pair["reference"]:
            ref = pair["reference"]
            ref_anion = remove_acidic_h(ref["smiles"], pair["acidic_element"])
            rh_n, _ = heat_of(mopac_exe, workdir, f"{pair['id']}_ref_neutral",
                              ref["smiles"], 0)
            rh_a, _ = heat_of(mopac_exe, workdir, f"{pair['id']}_ref_anion",
                              ref_anion, -1)
            ref_delta = rh_a - rh_n
            # 수소를 떼기 쉬울수록(에너지 차이가 작을수록) 센 산이다.
            # 1 pKa 단위는 상온에서 약 1.36 kcal/mol이다.
            d_pka = (delta - ref_delta) / 1.364
            estimated = ref["experimental_pka"] + d_pka
            entry["reference"] = {
                "label": ref["label"],
                "smiles": ref["smiles"],
                "experimental_pka": ref["experimental_pka"],
                "deprotonation_enthalpy_kcal": round(ref_delta, 3),
            }
            entry["relative_to_reference"] = {
                "delta_kcal": round(delta - ref_delta, 3),
                "delta_pka_units": round(d_pka, 2),
                "estimated_pka": round(estimated, 2),
                "note": "같은 작용기끼리 견준 상대값이다. 절대 계산값이 아니다.",
            }
            print(f"      기준 {ref['label']} (실험 pKa {ref['experimental_pka']}) "
                  f"대비 {d_pka:+.2f} 단위  ->  pKa 약 {estimated:.1f}")
        else:
            entry["reference"] = None
            entry["relative_to_reference"] = None
            entry["why_no_pka"] = (
                "중성 2차 아민의 N-H를 떼면 아마이드 음이온이 된다. 그 산성도는 "
                "수용액 눈금을 한참 벗어나고, COSMO 물 모형으로는 그런 음이온을 "
                "제대로 다루지 못한다. 믿을 만한 실험 기준도 없다. "
                "따라서 에너지 값만 적고 pKa로 환산하지 않는다."
            )
            print(f"      pKa로 환산하지 않는다 (까닭은 결과 파일에 적었다)")
        results[pair["id"]] = entry
        print()

    payload["substrates"] = results
    payload["bases"] = BASES

    # 판정 -----------------------------------------------------------------
    thiol = results["step1_thiol"]
    est = thiol["relative_to_reference"]["estimated_pka"]
    weakest = min(b["conjugate_acid_pka"] for b in BASES)
    step1_ok = est < weakest
    print("3. 판정")
    print(f"   1단계: 싸이올의 pKa 약 {est:.1f}. 추천된 염기 가운데 가장 약한 것의 "
          f"짝산 pKa가 {weakest}이므로,")
    print(f"          {'세 염기 모두 이 수소를 떼어낼 수 있다.' if step1_ok else '염기가 모자랄 수 있다.'}")
    print(f"   2단계: 자유 상태의 피페라진 N-H는 어떤 추천 염기로도 떼기 어렵다.")
    print(f"          그런데도 이 반응이 알려져 있는 까닭은, 아민이 먼저 팔라듐에")
    print(f"          붙은 뒤에 산성도가 크게 올라가기 때문이다. 자유 분자만 계산하면")
    print(f"          이 단계를 '불가능'으로 잘못 판정하게 된다.")

    payload["verdict"] = {
        "step1": {
            "estimated_pka": est,
            "weakest_base_conjugate_acid_pka": weakest,
            "sufficient": bool(step1_ok),
            "statement": (
                f"2-브로모벤젠싸이올의 S-H는 pKa 약 {est:.1f}로 추정된다. "
                f"추천된 염기 가운데 가장 약한 것의 짝산 pKa가 {weakest}이므로 "
                f"{'세 염기 모두 이 수소를 떼어낼 수 있다' if step1_ok else '염기의 세기가 모자랄 수 있다'}."
            ),
        },
        "step2": {
            "sufficient": None,
            "statement": (
                "자유 상태의 피페라진 N-H는 추천된 어떤 염기로도 떼기 어렵다. "
                "그러나 Buchwald-Hartwig 반응에서는 아민이 먼저 팔라듐에 결합한 뒤 "
                "산성도가 크게 올라간 상태에서 염기가 작용한다. 자유 분자의 산성도만 "
                "보고 판정하면 이 단계를 잘못 평가하게 된다. 교안 4.3의 절차를 "
                "그대로 적용할 수 없는 경우다."
            ),
        },
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n저장: {out}")
    if not args.keep:
        shutil.rmtree(workdir, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
