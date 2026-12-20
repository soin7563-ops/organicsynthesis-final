"""보고서용 그림을 만든다.

배점에 "구조 정보를 이미지로 첨부해서 합성 경로를 정리할 것"이 명시되어 있다.
그림 다섯 장을 만든다.

  fig1_funnel.png     경로 후보를 무엇으로 걸러 하나로 좁혔는가.
  fig2_route.png      고른 합성 경로. 구조식과 반응 화살표.
  fig3_conditions.png 두 조건 모델의 상위 후보 비교.
  fig4_yields.png     두 수율 모델의 적용 여부와 예측값, 불확실성.
  fig5_extra.png      가산점 분석 셋.

모든 수치는 results/<이름>/raw/ 의 파일에서 읽는다. 코드에 숫자를 적지 않는다.
"""

import argparse
import json
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib import font_manager
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

# 한글이 깨지지 않도록 윈도우에 있는 글꼴을 찾아 쓴다.
for candidate in ("Malgun Gothic", "맑은 고딕", "Gulim", "Batang"):
    if any(f.name == candidate for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = candidate
        break
plt.rcParams["axes.unicode_minus"] = False

INK = "#1a1a1a"
MUTED = "#6b6b6b"
ACCENT = "#1f5c8b"
WARN = "#b3541e"
LIGHT = "#e8e8e8"


def load_reagent_names(path):
    """성분 이름표를 읽어 정규화된 SMILES를 열쇠로 하는 사전을 만든다.

    모델마다 같은 물질을 다르게 적는다. 예를 들어 수산화나트륨을 ASKCOS는
    O[Na]로, Parrot은 [Na+].[OH-]로 낸다. RDKit으로 정규화해 두면 어느 쪽이
    들어와도 같은 이름을 찾는다.
    """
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


def pretty(smiles, table):
    """성분을 사람이 읽는 이름으로 바꾼다. 모르는 것은 원문을 그대로 둔다."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    key = Chem.MolToSmiles(mol) if mol is not None else smiles
    name = table.get(key) or table.get(smiles)
    if name:
        return name
    # 이름을 모르면 너무 길지 않게 줄여 보여 준다.
    return smiles if len(smiles) <= 24 else smiles[:21] + "…"


# 결합 하나의 길이(화소). 모든 분자를 같은 자로 그린다. 이 값을 주지
# 않으면 RDKit 이 분자마다 제 칸을 꽉 채우도록 늘리기 때문에, 고리가
# 하나인 분자와 셋인 분자가 같은 크기로 보이고 결합 길이가 제각각이 된다.
# 한 장 안에서 크기가 따로 노는 것이 경로 그림을 가장 어설퍼 보이게 한다.
BOND_PX = 44


def draw_molecule(smiles, width=500, height=330):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"읽지 못한 SMILES: {smiles}")
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = True
    opts.bondLineWidth = 2
    opts.fixedBondLength = BOND_PX     # 분자마다 같은 자로 그린다
    opts.padding = 0.06
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def png_to_axes(ax, png_bytes):
    import io

    import matplotlib.image as mpimg

    ax.imshow(mpimg.imread(io.BytesIO(png_bytes), format="png"))
    ax.axis("off")


# 그림은 본문에서 폭 17 cm(6.69 인치)로 줄여 들어간다. 그림을 넓게 그릴수록
# 글자는 그만큼 작게 찍힌다. 12 인치로 그리면 7 pt 가 본문에서 3.9 pt 가 되어
# 읽을 수 없다. 그래서 글자 크기를 그림 폭에서 거꾸로 계산한다.
DISPLAY_W_IN = 6.69


def pt(fig_w_in, want_pt):
    """본문에서 want_pt 로 보이게 하려면 그림 안에서 몇 pt 여야 하는가."""
    return round(want_pt * fig_w_in / DISPLAY_W_IN, 1)



def figure_funnel(res_dir, out_path):
    """경로를 어떻게 좁혔는가. 내보낸 25개에서 고른 하나까지.

    이 그림이 없으면 보고서가 '고른 경로는 7번이다' 라고 갑자기 말하게 된다.
    몇 개에서 몇 개로 줄었고 무엇이 걸러냈는지를 먼저 보여 준다.

    471개 탐색 / 238개 해결은 모델 안쪽 숫자라 여기 넣지 않는다. 깔때기는
    사람이 판단한 구간만 보여 준다.
    """
    s = json.loads((res_dir / "summary.json").read_text(encoding="utf-8"))
    r = s["route"]
    cand, search = r["candidates"], r["search"]

    gates = [
        (cand["exported_route_count"], "내보낸 경로", None),
        (cand["step_count_distribution"]["2"], "2단계 경로",
         "1단계 경로는 산출율\n모델을 쓸 수 없어 제외"),
        (cand["routes_with_pd_required_cn_step"], "팔라듐이 필요한\nC–N 단계가 있는 경로",
         "C–N 단계가 없거나\n팔라듐 없이 되는 것 제외"),
        (1, "고른 경로", "출발물질과 반응 유형이\n가장 표준적인 것"),
    ]
    assert search["exported_route_count"] == gates[0][0]

    fw = 11.0
    fig, ax = plt.subplots(figsize=(fw, 3.5), dpi=200)
    top = gates[0][0]
    xs = [i * 1.0 for i in range(len(gates))]
    half = [g[0] / top / 2 for g in gates]

    # 관문 사이를 사다리꼴로 잇는다. 줄어든 몫이 눈에 보이게.
    for i in range(len(gates) - 1):
        ax.fill(
            [xs[i], xs[i + 1], xs[i + 1], xs[i]],
            [half[i], half[i + 1], -half[i + 1], -half[i]],
            color=ACCENT, alpha=0.16, linewidth=0, zorder=1,
        )

    for i, (n, name, why) in enumerate(gates):
        last = i == len(gates) - 1
        col = WARN if last else ACCENT
        h = max(half[i], 0.012)        # 1개도 보이게 바닥을 둔다
        ax.fill([xs[i] - 0.055, xs[i] + 0.055, xs[i] + 0.055, xs[i] - 0.055],
                [h, h, -h, -h], color=col, zorder=3)
        ax.text(xs[i], 0.60, name, ha="center", va="bottom",
                fontsize=pt(fw, 7.4), color=INK, linespacing=1.4)
        ax.text(xs[i], -0.62, f"{n}개", ha="center", va="top",
                fontsize=pt(fw, 11.0), color=col, fontweight="bold")
        if why:
            ax.annotate("", xy=(xs[i] - 0.14, 0.0), xytext=(xs[i] - 0.86, 0.0),
                        arrowprops=dict(arrowstyle="->", color=MUTED, linewidth=1.0))
            ax.text(xs[i] - 0.5, 0.12, why, ha="center", va="bottom",
                    fontsize=pt(fw, 6.6), color=MUTED, linespacing=1.4)

    ax.set_xlim(-0.45, xs[-1] + 0.45)
    ax.set_ylim(-1.08, 1.02)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  {out_path.name}")


def figure_route(res_dir, names, out_path):
    """경로 그림. 각 단계를 반응물 + 반응물 -> 생성물로 그린다."""
    steps = json.loads((res_dir / "raw" / "route_reactions.json").read_text(encoding="utf-8"))

    rows = []
    for s in steps:
        left, right = s["forward_reaction_smiles"].split(">>")
        rows.append((left.split("."), right, s))

    # 그림은 본문에서 폭 17 cm(약 6.7인치)로 줄여 들어간다. 그림을 넓게
    # 그릴수록 글자는 그만큼 작게 찍힌다. 15인치로 그리면 9 pt 가 본문에서
    # 4 pt 가 된다 — 읽을 수 없다. 그래서 폭을 좁히고 글자를 키운다.
    #   본문에 찍히는 크기 = fontsize x 6.7 / (그림 폭, 인치)
    # 칸마다 폭을 달리 준다. '+' 와 화살표 칸이 분자 칸과 같은 폭을 먹으면
    # 그림의 절반이 기호 자리로 가고 정작 구조가 작아진다.
    n_cols = max(len(r[0]) * 2 for r in rows) + 1
    ratios = []
    for i in range(n_cols):
        if i == n_cols - 2:
            ratios.append(1.15)       # 화살표
        elif i % 2 == 1:
            ratios.append(0.75)       # 더하기
        else:
            ratios.append(3.0)        # 분자
    fig_w = 1.05 * sum(ratios)
    name_pt = pt(fig_w, 7.2)
    fig, axes = plt.subplots(
        len(rows), n_cols, figsize=(fig_w, 2.30 * len(rows)), dpi=200,
        gridspec_kw={"width_ratios": ratios},
    )
    if len(rows) == 1:
        axes = [axes]

    for row_i, (reactants, product, step) in enumerate(rows):
        row = axes[row_i]
        for ax in row:
            ax.axis("off")
        col = 0
        for i, smi in enumerate(reactants):
            png_to_axes(row[col], draw_molecule(smi))
            label = names.get(smi, {}).get("ko", "")
            row[col].set_title(label, fontsize=name_pt, color=INK, pad=3)
            col += 1
            if i < len(reactants) - 1:
                row[col].text(0.5, 0.5, "+", ha="center", va="center",
                              fontsize=name_pt * 2.2, color=MUTED)
                col += 1
        row[col].text(0.5, 0.56, "→", ha="center", va="center",
                      fontsize=name_pt * 2.8, color=ACCENT)
        row[col].text(0.5, 0.28, f"{step['forward_step']}단계",
                      ha="center", va="center", fontsize=name_pt, color=MUTED)
        col += 1
        png_to_axes(row[col], draw_molecule(product))
        row[col].set_title(names.get(product, {}).get("ko", ""),
                           fontsize=name_pt, color=INK, pad=3)
    # 그림 안에 제목을 넣지 않는다. 보고서가 그림 바로 아래에
    # 같은 번호의 설명을 달기 때문에 제목이 두 번 보이게 된다.
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  {out_path.name}")


def figure_conditions(res_dir, names_table, out_path):
    """두 조건 모델의 상위 후보를 나란히 둔다. 점수 축은 공유하지 않는다."""
    askcos = json.loads((res_dir / "raw" / "askcos_raw.json").read_text(encoding="utf-8"))
    parrot = json.loads((res_dir / "raw" / "parrot_raw.json").read_text(encoding="utf-8"))
    route = json.loads((res_dir / "raw" / "route_reactions.json").read_text(encoding="utf-8"))

    # Parrot 결과는 정규화된 반응식을 열쇠로 들고 있고, 반응물 순서가 바뀌어 있을
    # 수 있다. 그래서 문자열로 찾지 않고 분자 단위로 같은 반응인지 따진다.
    def same_reaction(a, b):
        try:
            la, ra = a.split(">>")
            lb, rb = b.split(">>")
        except ValueError:
            return False
        norm = lambda s: sorted(
            Chem.MolToSmiles(m)
            for m in (Chem.MolFromSmiles(x) for x in s.split("."))
            if m is not None
        )
        return norm(la) == norm(lb) and norm(ra) == norm(rb)

    def parrot_for(reaction_smiles):
        for key, value in parrot["results"].items():
            if same_reaction(key, reaction_smiles):
                return value
        return None

    steps = [
        ("vortioxetine_step1", route[0]["forward_reaction_smiles"],
         "1단계 · 아릴 싸이오에터 형성"),
        ("vortioxetine_step2", route[1]["forward_reaction_smiles"],
         "2단계 · Buchwald–Hartwig 커플링"),
    ]

    fw = 11.0
    fig, axes = plt.subplots(2, 2, figsize=(fw, 5.4), dpi=200)
    # 그림 안에 제목을 넣지 않는다. 보고서가 그림 바로 아래에
    # 같은 번호의 설명을 달기 때문에 제목이 두 번 보이게 된다.

    for r, (key, rxn, title) in enumerate(steps):
        # 왼쪽: ASKCOS
        ax = axes[r][0]
        conds = askcos["results"][key]["response"][:3]
        labels, scores = [], []
        for i, c in enumerate(conds, 1):
            parts = [pretty(a["smi_or_name"], names_table)
                     for a in c["agents"] if not a.get("role")]
            temp = c.get("temperature")
            tc = f"{temp - 273.15:.0f} °C" if temp else "온도 없음"
            joined = " + ".join(parts) if parts else "(추가 성분 없음)"
            labels.append(f"{i}위 · {tc}\n" + "\n".join(textwrap.wrap(joined, 15)))
            scores.append(c["score"])
        y = range(len(scores))[::-1]
        ax.barh(list(y), scores, color=ACCENT, height=0.62)
        ax.set_yticks(list(y))
        ax.set_yticklabels(labels, fontsize=pt(fw, 7.0))
        ax.set_xlabel("ASKCOS score (시약 확률의 곱)", fontsize=pt(fw, 6.8))
        ax.set_title(f"ASKCOS · {title}", fontsize=pt(fw, 7.2), color=INK)
        ax.spines[["top", "right"]].set_visible(False)

        # 오른쪽: Parrot
        ax = axes[r][1]
        pr = parrot_for(rxn)
        if pr is None:
            raise ValueError(f"Parrot 결과에서 같은 반응을 찾지 못했다: {rxn}")
        cands = pr["candidates"][:3]
        labels, scores = [], []
        for c in cands:
            slots = [pretty(c[k], names_table)
                     for k in ("catalyst1", "solvent1", "solvent2", "reagent1", "reagent2")
                     if c[k]]
            joined = " + ".join(slots) if slots else "(모든 칸이 빔)"
            labels.append(f"{c['top_k']}\n" + "\n".join(textwrap.wrap(joined, 15)))
            scores.append(c["score"])
        y = range(len(scores))[::-1]
        ax.barh(list(y), scores, color=WARN, height=0.62)
        ax.set_yticks(list(y))
        ax.set_yticklabels(labels, fontsize=pt(fw, 7.0))
        ax.set_xlabel("Parrot score (빔서치 순위 점수, 음수)", fontsize=pt(fw, 6.8))
        ax.set_title(f"Parrot · {title}", fontsize=pt(fw, 7.2), color=INK)
        ax.spines[["top", "right"]].set_visible(False)

    fig.text(0.5, 0.005,
             "두 점수는 정의가 달라 서로 비교하지 않는다. "
             "ASKCOS는 시약 확률의 곱이고, Parrot은 빔서치 순위 점수다.",
             ha="center", fontsize=pt(fw, 6.6), color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(out_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  {out_path.name}")


def figure_yields(res_dir, out_path):
    """수율 모델 두 종의 적용 여부와, 적용 가능한 쪽의 예측값·불확실성."""
    drfp = json.loads((res_dir / "raw" / "drfp_yield.json").read_text(encoding="utf-8"))
    ybert = json.loads((res_dir / "raw" / "yieldbert_yield.json").read_text(encoding="utf-8"))

    fw = 11.0
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(fw, 4.4), dpi=200)
    # 그림 안에 제목을 넣지 않는다. 보고서가 그림 바로 아래에
    # 같은 번호의 설명을 달기 때문에 제목이 두 번 보이게 된다.

    # 왼쪽: 범위 안 성능 비교
    models = ["Yield-BERT", "DRFP + 랜덤포레스트"]
    maes = [ybert["test_mae_percentage_points"], drfp["test_mae_percentage_points"]]
    r2s = [ybert["test_r2"], drfp["test_r2"]]
    x = range(len(models))
    bars = ax1.bar(list(x), maes, color=[ACCENT, WARN], width=0.38)
    ax1.set_xlim(-0.6, len(models) - 0.4)
    ax1.set_xticks(list(x))
    ax1.set_xticklabels(models, fontsize=pt(fw, 6.7))
    # y축을 두지 않는다. matplotlib 이 세로로 돌린 한글의 폭을 잘못 재서
    # 축 이름이 눈금 숫자 위에 포개졌고, labelpad 로도 떨어지지 않았다.
    # 값은 막대 위에 그대로 적으므로 축이 없어도 읽는 데 지장이 없다.
    ax1.set_yticks([])
    ax1.spines["left"].set_visible(False)
    ax1.set_title("학습 범위 안에서의 정확도\n평균절대오차 (%p) · 낮을수록 좋다",
                  fontsize=pt(fw, 7.4), color=INK)
    for b, mae, r2 in zip(bars, maes, r2s):
        ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.6,
                 f"{mae:.2f} %p\nR² {r2:.3f}", ha="center", fontsize=pt(fw, 5.9), color=INK)
    ax1.set_ylim(0, max(maes) * 1.35)
    ax1.spines[["top", "right"]].set_visible(False)

    # 오른쪽: 표적 2단계에 대한 적용 판정. 수율 축(0~100 %) 위에 그린다.
    step2 = drfp["steps"]["vortioxetine_step2"]
    pred = step2["predicted_yield"]
    std = step2["tree_std_pp"]
    lo, hi = max(0.0, pred - std), min(100.0, pred + std)

    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 2)
    ax2.set_yticks([1.35, 0.6])
    ax2.set_yticklabels(["Yield-BERT", "DRFP +\n랜덤포레스트"], fontsize=pt(fw, 6.7))
    ax2.set_xlabel("산출율 (%)", fontsize=pt(fw, 6.7))
    ax2.set_title("표적 2단계에 대한 판정", fontsize=pt(fw, 7.4), color=INK)
    ax2.spines[["top", "right", "left"]].set_visible(False)
    ax2.tick_params(axis="y", length=0)
    ax2.tick_params(axis="x", labelsize=pt(fw, 6.2))

    # Yield-BERT: 적용 불가. 값을 찍지 않고 띠만 회색으로 둔다.
    ax2.add_patch(plt.Rectangle((0, 1.18), 100, 0.34, color=LIGHT))
    ax2.text(50, 1.35, "적용 불가 — 학습 아민이 4-메틸아닐린으로 고정",
             ha="center", va="center", fontsize=pt(fw, 6.3), color=WARN)
    ax2.text(50, 1.02, "정확하지만 쓸 수 없다", ha="center", va="center",
             fontsize=pt(fw, 5.9), color=MUTED, style="italic")

    # DRFP: 예측값과 나무들의 흩어짐을 함께 보인다.
    ax2.add_patch(plt.Rectangle((lo, 0.45), hi - lo, 0.3, color=ACCENT, alpha=0.25))
    ax2.plot([pred, pred], [0.42, 0.78], color=ACCENT, lw=2.5)
    ax2.text(pred, 0.86, f"{pred:.1f} %", ha="center", fontsize=pt(fw, 6.7),
             color=ACCENT, weight="bold")
    ax2.text(hi + 2, 0.6, f"±{std:.1f} %포인트\n(나무 1000그루의 표준편차)",
             va="center", fontsize=pt(fw, 5.5), color=MUTED)
    ax2.text(50, 0.18, "쓸 수 있지만 정확하지 않다", ha="center", va="center",
             fontsize=pt(fw, 5.9), color=MUTED, style="italic")

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  {out_path.name}")


def figure_extra(res_dir, out_path):
    """가산점 분석 세 가지를 한 장에 모은다.

    왼쪽  추천 온도와 피페라진의 녹는점
    가운데 산성도 눈금 위의 싸이올과 염기
    오른쪽 반응 중심을 가로막는 원자 수
    """
    summary = json.loads((res_dir / "summary.json").read_text(encoding="utf-8"))
    extra = summary.get("extra_analyses") or {}
    if not extra:
        print("  (가산점 분석 결과가 없어 건너뜀)")
        return

    fw = 14.0
    fig, axes = plt.subplots(1, 3, figsize=(fw, 4.5))

    # --- 왼쪽: 온도와 상태 ------------------------------------------------
    # 피페라진은 2단계에만 들어가므로 2단계 후보만 보인다.
    ax = axes[0]
    state = extra["state_at_temperature"]
    mp = state["conclusion"]["piperazine_melting_point_C"]
    step2 = [a for a in state["assessments"] if a["step"] == 2]
    labels = [f"{a['rank']}순위" for a in step2]
    values = [a["temperature_C"] for a in step2]
    y = list(range(len(values)))
    # 통상 범위를 먼저 깔아 비교 기준을 보인다.
    ax.axvspan(80, 110, color=ACCENT, alpha=0.10, zorder=0)
    ax.barh(y, values, color=WARN, height=0.55, zorder=2)
    ax.axvline(mp, color=INK, linestyle="--", linewidth=1.4, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=pt(fw, 7.0))
    ax.invert_yaxis()
    ax.set_xlim(0, 190)
    ax.set_ylim(len(values) + 0.5, -1.25)
    ax.set_xlabel("ASKCOS가 2단계에 제시한 온도 (°C)", fontsize=pt(fw, 6.7))
    ax.set_title("가. 추천 온도에서 피페라진은 고체다", fontsize=pt(fw, 7.2), color=INK)
    for i, v in enumerate(values):
        ax.text(v + 2, i, f"{v:.1f}", va="center", fontsize=pt(fw, 6.7), color=MUTED)
    # 두 설명을 같은 자리에 두면 글자가 겹친다. 녹는점은 오른쪽 끝에 붙여
    # 칸 밖으로 넘치지 않게 하고, 통상 범위는 그 아래 띠 안에 둔다.
    ax.text(188, -1.15, f"피페라진 녹는점\n{mp} °C (실험값)",
            fontsize=pt(fw, 6.0), color=INK, va="top", ha="right")
    ax.text(88, 2.45, "통상 범위\n80~110 °C", fontsize=pt(fw, 6.0), color=ACCENT,
            va="top", ha="center")
    ax.spines[["top", "right"]].set_visible(False)

    # --- 가운데: 산성도 ---------------------------------------------------
    ax = axes[1]
    base = extra["base_suitability"]
    thiol_pka = base["verdict"]["step1"]["estimated_pka"]
    # 짝산 pKa가 같은 염기는 한 점으로 묶는다.
    grouped = {}
    for b in base["bases"]:
        grouped.setdefault(b["conjugate_acid_pka"], []).append(b["name"])
    points = [(thiol_pka, "2-브로모벤젠싸이올 S–H\n(계산 추정)", WARN, -1)]
    for pka, names in sorted(grouped.items()):
        points.append((pka, "\n".join(names) + "\n짝산 pKa", ACCENT, 1))

    ax.set_xlim(0, 22)
    ax.set_ylim(-1.05, 1.25)
    ax.plot([0, 22], [0, 0], color=LIGHT, linewidth=3,
            solid_capstyle="butt", zorder=1)
    # 위쪽 꼬리표가 둘 이상이면 같은 높이에서 서로 부딪힌다. 번갈아 올린다.
    up = 0
    for pka, label, color, side in points:
        ax.plot([pka], [0], "o", color=color, markersize=9, zorder=3)
        if side > 0:
            lift = 0.26 + 0.26 * (up % 2)
            up += 1
        else:
            lift = -0.26
        ax.annotate(label, (pka, 0), xytext=(pka, lift),
                    ha="center", va="bottom" if side > 0 else "top",
                    fontsize=pt(fw, 6.0), color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.8))
    ax.annotate("", xy=(3.0, 1.08), xytext=(19.0, 1.08),
                arrowprops=dict(arrowstyle="<-", color=MUTED, linewidth=1.1))
    ax.text(11, 1.12, "오른쪽일수록 센 염기", ha="center",
            fontsize=pt(fw, 6.2), color=MUTED)
    ax.set_yticks([])
    ax.set_xlabel("pKa (작을수록 센 산)", fontsize=pt(fw, 6.7))
    ax.set_title("나. 추천된 염기는 싸이올의 수소를 뗄 수 있다",
                 fontsize=pt(fw, 7.2), color=INK)
    ax.spines[["top", "right", "left"]].set_visible(False)

    # --- 오른쪽: 접근성 ---------------------------------------------------
    ax = axes[2]
    acc = extra["accessibility_3d"]["results"]
    order = ["reference_bromobenzene", "step1_aryl_iodide", "intermediate_CBr"]
    short = {
        "reference_bromobenzene": "브로모벤젠\n(기준)",
        "step1_aryl_iodide": "1단계 아릴\n아이오다이드",
        "intermediate_CBr": "중간체\nC–Br (2단계)",
    }
    vals = [acc[k]["perpendicular_to_ring"]["mean_heavy_atoms_within_3.5A"]
            for k in order]
    cols = [LIGHT, ACCENT, WARN]
    bars = ax.bar(range(len(order)), vals, color=cols, width=0.55,
                  edgecolor=INK, linewidth=0.6)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([short[k] for k in order], fontsize=pt(fw, 6.7))
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(0, max(vals) * 1.55 + 0.5)
    ax.set_title("다. 중간체의 C–Br 자리만 가려져 있다\n"
                 "3.5 Å 안의 무거운 원자 수",
                 fontsize=pt(fw, 7.2), color=INK)
    for bar, v, k in zip(bars, vals, order):
        d = acc[k]["perpendicular_to_ring"]["mean_nearest_distance_A"]
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.12,
                f"{v:.2f}개\n({d:.2f} Å)",
                ha="center", fontsize=pt(fw, 6.2), color=INK)
    ax.spines[["top", "right"]].set_visible(False)
    # 그림 안에 제목을 넣지 않는다. 보고서가 그림 바로 아래에
    # 같은 번호의 설명을 달기 때문에 제목이 두 번 보이게 된다.
    # 형태 개수는 분자마다 다르다. 지어내지 말고 실제로 쓴 개수를 적는다.
    used = sorted({acc[k]["conformers_used"] for k in acc})
    used_text = (
        f"저에너지 형태 {used[0]}개" if len(used) == 1
        else f"저에너지 형태 {used[0]}~{used[-1]}개"
    )
    fig.text(0.5, 0.015,
             "가: EPI Suite MPBPWIN v1.44  ·  "
             f"나: {base['method']['program']} PM6, 탈양성자화 에너지는 COSMO(물)  ·  "
             f"다: RDKit ETKDG + MMFF94, 분자별 {used_text}의 평균",
             ha="center", fontsize=pt(fw, 5.9), color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out_path, dpi=200, facecolor="white")
    plt.close(fig)
    print(f"  {out_path.name}")


def main():
    parser = argparse.ArgumentParser("make_figures")
    parser.add_argument("--results", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument(
        "--reagent-names",
        default=str(Path(__file__).resolve().parent / "reagent_names.json"),
    )
    args = parser.parse_args()

    res_dir = Path(args.results)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    names = json.loads((res_dir / "names.json").read_text(encoding="utf-8"))
    names_table = load_reagent_names(args.reagent_names)

    print("그림 생성:")
    figure_funnel(res_dir, out_dir / "fig1_funnel.png")
    figure_route(res_dir, names, out_dir / "fig2_route.png")
    figure_conditions(res_dir, names_table, out_dir / "fig3_conditions.png")
    figure_yields(res_dir, out_dir / "fig4_yields.png")
    figure_extra(res_dir, out_dir / "fig5_extra.png")
    print(f"\n저장 위치: {out_dir}")


if __name__ == "__main__":
    main()
