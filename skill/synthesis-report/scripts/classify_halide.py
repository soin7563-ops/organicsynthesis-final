"""반응에서 실제로 치환되는 아릴 할라이드를 찾아 Pd 필요 여부를 판정한다.

아릴할라이드 + N-H 조합이라고 모두 Buchwald-Hartwig은 아니다. 두 가지를 구별해야 한다.

1) 어느 할로젠이 실제로 떨어져 나가는가
   분자에 할로젠이 여러 개 있어도 반응에 참여하는 것은 보통 하나다.
   나머지는 생성물에 그대로 남는 방관자 치환기다.
   반응물과 생성물의 할로젠 주변 환경을 대조해 사라진 것만 고른다.

2) 그 자리가 Pd 촉매를 필요로 하는가
   전자가 부족한 자리면 금속 없이 친핵성 방향족 치환(SNAr)이 일어난다.
     - 아진 고리(방향족 N 포함): 2-/4-할로피리딘, 4-클로로퀴나졸린 등
     - 강한 전자끌개(NO2, CN, C=O, SO2)가 같은 고리에 붙은 경우
   아릴 플루오라이드는 C-F 산화적 부가가 사실상 일어나지 않아 항상 SNAr로 본다.
   둘 다 아니면 평범한 전자 중성 고리이므로 Pd가 필요하다 = 진짜 BH.

DRFP의 AstraZeneca 자료는 포스핀 리간드를 쓴 Pd 커플링이므로
SNAr 단계에 그 모델을 적용하면 안 된다.
"""

from collections import Counter

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

# BH 대상이 될 수 있는 할로젠. F는 산화적 부가가 안 되므로 제외하고 따로 다룬다.
PD_CAPABLE_HALOGENS = {"Cl", "Br", "I"}
ALL_HALOGENS = {"F", "Cl", "Br", "I"}

EWG_PATTERNS = {
    "nitro": Chem.MolFromSmarts("[$([NX3](=O)=O),$([NX3+](=O)[O-])]"),
    "nitrile": Chem.MolFromSmarts("[NX1]#[CX2]"),
    "carbonyl": Chem.MolFromSmarts("[CX3]=[OX1]"),
    "sulfonyl": Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])"),
}


def _ewg_atom_names(mol):
    """전자끌개에 속한 원자 인덱스 -> 이름."""
    named = {}
    for name, patt in EWG_PATTERNS.items():
        if patt is None:
            continue
        for match in mol.GetSubstructMatches(patt):
            for idx in match:
                named.setdefault(idx, name)
    return named


def _halide_signature(mol, hal_idx, radius=2):
    """할로젠 주변 환경을 정규 SMILES 문자열로 요약한다.

    같은 분자 안의 서로 다른 할로젠, 그리고 반응물과 생성물의 할로젠을
    구별해 대조하기 위한 지문이다.
    """
    env = Chem.FindAtomEnvironmentOfRadiusN(mol, radius, hal_idx)
    if not env:
        return mol.GetAtomWithIdx(hal_idx).GetSymbol()
    atoms = set()
    for bond_idx in env:
        bond = mol.GetBondWithIdx(bond_idx)
        atoms.add(bond.GetBeginAtomIdx())
        atoms.add(bond.GetEndAtomIdx())
    atoms.add(hal_idx)
    try:
        return Chem.MolFragmentToSmiles(
            mol, atomsToUse=sorted(atoms), bondsToUse=list(env), canonical=True
        )
    except Exception:
        return mol.GetAtomWithIdx(hal_idx).GetSymbol()


def aryl_halides(smiles):
    """분자 안의 아릴 할라이드 목록. 각 항목에 활성화 판정과 환경 지문을 담는다."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return []

    ring_info = mol.GetRingInfo()
    ewg_named = _ewg_atom_names(mol)
    out = []

    for atom in mol.GetAtoms():
        sym = atom.GetSymbol()
        if sym not in ALL_HALOGENS:
            continue
        nbrs = atom.GetNeighbors()
        if len(nbrs) != 1:
            continue
        carbon = nbrs[0]
        if not carbon.GetIsAromatic():
            continue

        c_idx = carbon.GetIdx()
        ring_atoms = set()
        for r in ring_info.AtomRings():
            if c_idx in r:
                ring_atoms.update(r)

        azine = any(
            mol.GetAtomWithIdx(i).GetSymbol() == "N" and mol.GetAtomWithIdx(i).GetIsAromatic()
            for i in ring_atoms
        )

        ewg_names = set()
        for i in ring_atoms:
            for nb in mol.GetAtomWithIdx(i).GetNeighbors():
                if nb.GetIdx() not in ring_atoms and nb.GetIdx() in ewg_named:
                    ewg_names.add(ewg_named[nb.GetIdx()])

        if sym == "F":
            verdict = "아릴 플루오라이드 (SNAr 전용, Pd 산화적 부가 불가)"
            needs_pd = False
        elif azine:
            verdict = "활성 - 아진 고리 (SNAr 가능, Pd 불필요)"
            needs_pd = False
        elif ewg_names:
            verdict = f"활성 - 전자끌개 {sorted(ewg_names)} (SNAr 가능)"
            needs_pd = False
        else:
            verdict = "비활성 - 전자 중성 고리 (Pd 필요 = 진짜 Buchwald-Hartwig)"
            needs_pd = True

        out.append(
            {
                "halogen": sym,
                "signature": _halide_signature(mol, atom.GetIdx()),
                "verdict": verdict,
                "needs_pd": needs_pd,
                "azine_ring": azine,
                "ewg": sorted(ewg_names),
            }
        )

    return out


def displaced_halides(reactant_smiles_list, product_smiles):
    """반응물에는 있고 생성물에는 없는 아릴 할라이드만 돌려준다."""
    reactant_halides = []
    for smi in reactant_smiles_list:
        reactant_halides.extend(aryl_halides(smi))

    product_sigs = Counter(h["signature"] for h in aryl_halides(product_smiles))

    gone = []
    for h in reactant_halides:
        if product_sigs[h["signature"]] > 0:
            product_sigs[h["signature"]] -= 1  # 생성물에 남아 있는 방관자
        else:
            gone.append(h)
    return gone


if __name__ == "__main__":
    tests = [
        (
            ["C1CNCCN1", "Sc1ccccc1Br"],
            "Sc1ccccc1N1CCNCC1",
            "보티옥세틴 - 피페라진 + 2-브로모티오페놀",
        ),
        (
            ["Nc1ccc(F)c(Cl)c1", "COc1cc2ncnc(Cl)c2cc1O"],
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1O",
            "게피티닙 - 방관자 Cl이 섞인 경우",
        ),
        (
            ["C#Cc1cccc(N)c1", "Fc1cc2ncnc(Cl)c2cc1F"],
            "C#Cc1cccc(Nc2ncnc3cc(F)c(F)cc23)c1",
            "엘로티닙 - 4-클로로퀴나졸린",
        ),
        (
            ["CCOC(=O)c1ccccc1N", "O=[N+]([O-])c1cc(Cl)ccc1F"],
            "CCOC(=O)c1ccccc1Nc1ccc(Cl)cc1N",
            "클로자핀 - 나이트로 활성화 ArF",
        ),
    ]
    for reactants, product, label in tests:
        print(f"\n{label}")
        gone = displaced_halides(reactants, product)
        if not gone:
            print("   치환된 아릴 할라이드 없음")
        for h in gone:
            print(f"   떨어진 {h['halogen']} ({h['signature']})")
            print(f"      -> {h['verdict']}")
