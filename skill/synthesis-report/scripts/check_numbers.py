"""작성된 보고서가 스킬의 규칙을 지켰는지 기계로 점검한다.

사람이 눈으로 보기 어려운 것만 본다.

  1. 보고서에 나온 숫자가 results/ 의 파일에 있는 값인가
  2. 적용 판정이 '불가'인 단계에 산출율 수치가 섞이지 않았는가
  3. 단계별 산출율을 곱한 값이 적히지 않았는가
  4. 두 모델의 점수를 비교하는 문장이 없는가
  5. 금지한 표현(면책 문구, 과장어, '수렴')이 없는가
  6. 그림 네 장이 모두 들어갔고 본문에서 언급되었는가
  7. 한 문단이 세 문장을 넘지 않는가
  8. 변환에서 조용히 깨지는 것이 없는가
     (제목 두 줄, 표 구분선 칸 수, 표 설명 번호, 그림 경로)

통과하지 못한 항목은 줄 번호와 함께 보고한다. 이 스크립트는 보고서를 고치지
않는다. 고치는 것은 사람이 아니라 스킬의 프롬프트다.

사용법:
    python check_numbers.py --report <report.md> --results <results/이름>
"""

import argparse
import json
import re
import sys
from pathlib import Path

# 윈도우 콘솔의 기본 인코딩(cp949)으로는 긴 줄표 같은 글자를 찍지 못한다.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

BANNED_PHRASES = [
    "참고용", "참고 자료일 뿐", "전문가의 확인", "전문가와 상의",
    "책임지지", "보증하지", "면책",
    "획기적", "놀라운", "완벽한", "혁신적", "탁월한",
    # 한계를 적어 놓고 변명을 덧붙이는 자리. 대신 그 실패에서 무엇을
    # 얻었는지를 적는다.
    "결함이 아니라", "한계가 아니라",
]

# '사람이 골랐다'처럼 제3자가 한 일로 읽히는 표현. '직접'으로 쓴다.
THIRD_PERSON = ["사람이 ", "사람은 ", "사람의 판단", "연구자가 ", "작성자가 "]

# 역할이 다른 모델이 여섯이고 역할마다 둘씩이라, '두 모델'이라고만 쓰면
# 어느 둘인지 알 수 없다. 역할을 붙여 쓴다.
VAGUE_PAIR = re.compile(r"(?<![가-힣])두 모델")

# 두 모델의 점수를 견주는 문장을 찾는다. 어순이 자유로워 낱말의 동시 등장으로
# 판정한다. 점수라는 말과 두 모델 이름이 한 문장에 있고 비교하는 말이 붙으면
# 지적한다.
COMPARISON_WORDS = ("보다", "대비", "비교", "더 높", "더 낮", "우수", "앞선", "나은", "우위")



# 분량. 그림 네 장을 넣고 맑은 고딕으로 변환해 쪽수를 직접 세어 얻은 값이다.
# 19,197자가 21쪽이었다.
# 글자 수로 쪽수를 맞히려 하지 않는다. 재어 보니 맞지 않았다.
#   17,000자 원고 -> 18쪽 (한 쪽에 944자)
#   20,754자 원고 -> 17쪽 (한 쪽에 1,221자)
# 글자가 더 많은데 쪽수가 적었다. 표가 많으면 칸 안에 접히기 때문이다.
# 그래서 쪽수는 md_to_docx.py 가 Word 에게 직접 물어본다. 여기서는 글의
# 균형만 본다 ― 어느 절이 혼자 부풀었는지.
# 분량은 '줄글' 만 센다. 표와 그림은 빼고 센다.
#   표를 글자 수에 넣으면 두 가지가 한꺼번에 망가진다.
#   1) 표가 많은 절이 혼자 부풀어 보인다. 실제로 참고 절은 줄글이 43자인데
#      표 796자 때문에 '목표의 1.5배'로 잡혔다.
#   2) 분량을 줄이라고 하면 모델이 표를 지워 버린다. 표와 그림은 배점이고,
#      줄일 수 있는 것은 줄글뿐이다. 그 길을 막아 둔다.
TARGET_CHARS = 12500     # 절별 목표의 합(줄글). 상한이 아니라 겨냥하는 값이다.
WARN_CHARS = 15000       # 이쯤부터는 줄일 자리가 있다는 뜻이다.
MAX_CHARS = 19000        # 여기를 넘으면 쪽수와 무관하게 너무 길다.
MAX_TABLE_ROWS = 150     # 표 머리와 구분선을 포함한 줄 수

# 절별 목표 글자 수. 합계 15,000자. SKILL.md 5절과 같은 값이다.
# 총량만 알려 주면 어디를 줄여야 할지 알 수 없어, 절마다 따로 센다.
SECTION_BUDGET = {
    # 줄글만 센 값이다. 실제로 쓰인 분량을 재어 거기서 조금 줄여 잡았다.
    # 한 절이 계속 넘치면 그 절의 예산이 틀린 것이다. 모델을 더 조이지 말고
    # 이 숫자를 고친다.
    "요약": 500,
    "1": 700,     # 선정 근거. 짧아도 되지만 '왜 골랐나'는 반드시 있어야 한다
    "2": 1300,    # 표 둘 + 그림 하나가 따로 들어간다
    "3": 1300,    # 표 둘 + 그림 하나
    "4": 1300,    # 표 둘 + 그림 하나
    "5": 2600,    # 하위절 셋 + 표 셋 + 그림 하나. 다른 절보다 길 수밖에 없다
    "6": 1400,
    "7": 2800,    # 담을 것이 가장 많은 절
    "8": 400,
    "참고": 200,   # 거의 표다. 줄글은 몇 줄이면 된다
}
# 목표의 몇 배까지 봐주는가. 절 하나가 1.5배를 넘으면 그 절을 줄인다.
SECTION_SLACK = 1.5
# 표 하나의 길이 상한. 위의 MAX_TABLE_ROWS 와 다르다. 저쪽은 보고서
# 전체의 표 행수 합이고, 이쪽은 표 한 개의 길이다.
MAX_ROWS_ONE_TABLE = 15
SECTION_FLOOR = 0.35   # 예산의 35 % 에 못 미치면 쓴 것이 아니라 뺀 것이다
# 거의 표로 이루어진 절. 줄글이 몇 줄뿐인 것이 정상이라 미달 검사에서 뺀다.
TABLE_SECTIONS = {"참고"}

# 절마다 적어도 몇 개의 표가 있어야 하는가.
#   표와 그림은 가독성 30점의 조건이다. 그런데 분량에서 뺐다고 안심할 수 없다.
#   실제로 2판에서 모델이 5절의 표 셋을 통째로 줄글에 녹여 버렸고, 검사기는
#   번호만 보고 있어서 '통과'라고 했다. 있어야 할 것이 있는지를 따로 센다.
MIN_TABLES = {"1": 1, "2": 2, "3": 2, "4": 2, "5": 3, "참고": 2}

# 그림은 넉 장이고, 저마다 들어갈 절이 정해져 있다. 한 장을 두 절에 쓰거나
# 한 장을 빠뜨리면 지적한다. 2판은 fig1 을 1절과 2절에 두 번 넣었다.
FIGURE_HOME = {
    "figures/fig1_funnel.png": "2",
    "figures/fig2_route.png": "2",
    "figures/fig3_conditions.png": "3",
    "figures/fig4_yields.png": "4",
    "figures/fig5_extra.png": "5",
}

# 그림이 둘 이상 들어가는 절에서는 순서가 정해져 있다. 좁혀간 과정을 먼저
# 보여 주고 고른 것을 뒤에 둔다. 결과를 먼저 들이밀면 '7번'이 어디서 나온
# 번호인지 알 수 없다.
FIGURE_ORDER = ["figures/fig1_funnel.png", "figures/fig2_route.png"]

# 그림 이름을 두 군데 적지 않는다. 한 번 어긋나서, 이름을 바꾼 뒤에도 옛
# 목록이 남아 멀쩡히 들어 있는 그림을 '없다'고 했다. FIGURE_HOME 하나만 고친다.
FIGURES = [Path(f).stem for f in FIGURE_HOME]


def compares_scores(sentence):
    if "점수" not in sentence and "score" not in sentence.lower():
        return False
    if "ASKCOS" not in sentence or "Parrot" not in sentence:
        return False
    return any(w in sentence for w in COMPARISON_WORDS)


def collect_allowed_numbers(results_dir):
    """results/ 안의 모든 수치를 모은다. 보고서의 숫자는 이 집합 안에 있어야 한다."""
    allowed = set()

    def _add(f):
        # 절댓값도 함께 넣는다. 자료가 -12.68로 적은 차이를 보고서가
        # "12.68 %포인트 낮다"로 쓰는 것은 지어낸 수치가 아니다.
        for v in (f, abs(f)):
            allowed.add(round(v, 4))
            allowed.add(round(v, 2))
            allowed.add(round(v, 1))
            allowed.add(float(int(v)))

    def walk(value):
        if isinstance(value, dict):
            for v in value.values():
                walk(v)
        elif isinstance(value, list):
            for v in value:
                walk(v)
        elif isinstance(value, bool):
            pass
        elif isinstance(value, (int, float)):
            _add(float(value))
        elif isinstance(value, str):
            for m in re.findall(r"-?\d+\.?\d*", value):
                try:
                    _add(float(m))
                except ValueError:
                    continue

    for path in sorted(Path(results_dir).rglob("*.json")):
        try:
            walk(json.loads(path.read_text(encoding="utf-8")))
        except (json.JSONDecodeError, UnicodeDecodeError):
            print(f"  (건너뜀: 읽지 못한 파일 {path.name})")
    for path in sorted(Path(results_dir).rglob("*.csv")):
        for m in re.findall(r"-?\d+\.?\d*", path.read_text(encoding="utf-8-sig")):
            try:
                _add(float(m))
            except ValueError:
                continue
    return allowed


def main():
    parser = argparse.ArgumentParser("check_numbers")
    parser.add_argument("--report", required=True)
    parser.add_argument("--results", required=True)
    # 문단은 짧을수록 좋지만, 한도를 너무 낮게 잡으면 거의 모든 문단이 걸려
    # 정작 긴 것이 묻히고 모델이 전부 다시 쓰려 든다. 실제로 재어 보니
    # 한도 4 에서는 문단의 67 % 가 걸렸고, 가장 흔한 길이가 5 문장이었다.
    # 6 으로 두면 정말 긴 것(7~10 문장)만 20 % 가 걸린다. 고칠 만한 양이다.
    parser.add_argument("--max-sentences", type=int, default=6)
    args = parser.parse_args()

    report = Path(args.report)
    if not report.exists():
        print(f"보고서 파일이 없다: {report}")
        print("먼저 SKILL.md에 따라 보고서를 만든 뒤 다시 실행한다.")
        return 1
    text = report.read_text(encoding="utf-8-sig")
    # 보고서는 음수에 유니코드 빼기표(−)를 쓴다. 자료 쪽은 ASCII 붙임표(-)다.
    # 맞추지 않으면 멀쩡한 값이 전부 '출처 없는 수치'로 잡힌다.
    text = text.replace("\u2212", "-").replace("\u2013", "-")
    lines = text.splitlines()
    summary = json.loads((Path(args.results) / "summary.json").read_text(encoding="utf-8"))
    allowed = collect_allowed_numbers(args.results)

    problems = []

    # 1. 출처가 없는 숫자
    # 쪽 번호, 절 번호, 연도처럼 본문 구조에 쓰이는 작은 정수는 넘어간다.
    for i, line in enumerate(lines, 1):
        if line.strip().startswith(("#", "![", "|---", "<!--")):
            continue
        # 부호를 함께 잡는다. 빼지 않으면 -2.6892 가 2.6892 로 읽혀,
        # 자료에 멀쩡히 있는 값이 전부 '출처 없음'으로 잡힌다.
        # 앞뒤로 막는 글자는 ASCII만 센다. \w 를 쓰면 한글까지 막혀서
        # "0.9976이다" 처럼 조사가 붙은 수치를 통째로 놓친다.
        for m in re.finditer(r"(?<![0-9A-Za-z_.])(-?\d+\.\d+)(?![0-9A-Za-z_.])", line):
            value = round(float(m.group(1)), 4)
            # 보고서 쪽 값을 다시 반올림해서 비교하지 않는다. 그렇게 하면
            # 0.9981이 1.0으로 읽혀, 자료에 없는 값이 통과한다. 허용 집합에
            # 이미 자료값의 1·2자리 반올림이 들어 있다.
            if value not in allowed:
                problems.append((i, "출처 없는 수치", f"{m.group(1)} — results/ 에 없는 값"))

    # 2. 적용 불가 단계에 수치가 있는가
    for step_id, info in summary["yields"]["per_step"].items():
        if info["reported_yield_percent"] is None:
            step_no = info["forward_step"]
            for i, line in enumerate(lines, 1):
                if re.search(rf"{step_no}\s*단계", line) and re.search(r"\d+\.?\d*\s*%", line):
                    if "적용" not in line and "불가" not in line and "범위" not in line:
                        problems.append(
                            (i, "적용 불가 단계의 수치",
                             f"{step_no}단계는 산출율을 내지 않기로 했는데 % 값이 있다")
                        )

    # 3. 곱한 전체 산출율
    # "곱하지 않는다"고 밝힌 문장까지 잡으면 안 된다. 규칙을 지켰다고 적은
    # 자리를 위반으로 세는 꼴이 된다.
    DENIAL = ("않는다", "않았다", "말아야", "금지", "쓰지 않", "적지 않")
    for i, line in enumerate(lines, 1):
        if re.search(r"(전체|총|누적)\s*산출율", line) and re.search(r"\d", line):
            if any(d in line for d in DENIAL):
                continue
            problems.append((i, "전체 산출율", "단계별 산출율을 곱하지 않기로 했다"))

    # 4. 점수 비교 — 문장 단위로 본다
    for i, line in enumerate(lines, 1):
        for sentence in re.split(r"(?<=[.다])\s+", line):
            if compares_scores(sentence):
                problems.append(
                    (i, "점수 비교", "두 모델의 점수는 정의가 달라 비교하지 않는다")
                )
                break

    # 5. 금지 표현
    for i, line in enumerate(lines, 1):
        for phrase in BANNED_PHRASES:
            if phrase in line:
                problems.append((i, "금지 표현", f"'{phrase}'"))

    # 5-2. '사람이' — 제3자가 한 일처럼 읽힌다
    for i, line in enumerate(lines, 1):
        if line.strip().startswith(("#", "|")):
            continue
        for phrase in THIRD_PERSON:
            if phrase in line:
                problems.append((
                    i, "'사람' 표현",
                    f"'{phrase.strip()}' — 직접 한 일이다. '직접 골랐다'처럼 쓴다"
                ))

    # 5-3. '두 모델' — 어느 둘인지 알 수 없다
    # '두 조건 모델'처럼 역할이 사이에 끼면 이 정규식에 걸리지 않는다.
    for i, line in enumerate(lines, 1):
        if VAGUE_PAIR.search(line):
            problems.append((
                i, "'두 모델'",
                "어느 둘인지 밝힌다 — '두 조건 모델', '두 산출율 모델'"
            ))

    # 6. 그림 언급
    for fig in FIGURES:
        if fig not in text:
            problems.append((0, "그림 누락", f"{fig}.png 가 보고서에 없다"))
    for n in range(1, len(FIGURES) + 1):
        if not re.search(rf"그림\s*{n}", text):
            problems.append((0, "그림 언급 누락", f"본문이 '그림 {n}'을 언급하지 않는다"))

    # 6-2. 분량
    #
    # 모델은 자기 글이 몇 쪽이 될지 세지 못한다. 그래서 글자 수로 바꾸어 본다.
    # 그림 네 장과 표를 넣고 맑은 고딕으로 변환해 Word로 쪽수를 직접 셌다.
    # 쪽수는 여기서 어림하지 않는다. md_to_docx.py 가 Word 에게 묻는다.
    def is_prose(line):
        """줄글인가. 표·그림·설명 줄은 분량에서 뺀다."""
        s = line.strip()
        return not (s.startswith("|") or s.startswith("![")
                    or re.match(r"^\*(표|그림)\s*\d", s))

    prose = "\n".join(l for l in lines if is_prose(l))
    body_chars = len(re.sub(r"\s", "", prose))
    table_rows = len([l for l in lines if l.strip().startswith("|")])
    text_len = len(prose)
    if text_len > MAX_CHARS:
        problems.append((
            0, "분량 초과",
            f"줄글 {text_len:,}자. {MAX_CHARS:,}자를 넘으면 쪽수와 상관없이 너무 길다. "
            f"표와 그림을 지우지 말고 줄글을 줄인다. 목표는 {TARGET_CHARS:,}자다"
        ))
    elif text_len > WARN_CHARS:
        problems.append((
            0, "분량이 목표보다 많다",
            f"줄글 {text_len:,}자 — 목표 {TARGET_CHARS:,}자보다 많다. 다만 20쪽 제한에 "
            f"걸리는지는 글자 수로 알 수 없다. md_to_docx.py 를 돌려 Word 가 세어 준 "
            f"쪽수를 보고 판단한다. 20쪽 안이면 줄이지 않아도 된다"
        ))
    # 6-2-2. 절마다 따로 센다. 총량만 알려 주면 어디를 줄일지 알 수 없다.
    sections, cur = {}, None
    for line in lines:
        # 요약과 참고는 '## 요약' 으로도, 굵게만 쓴 '**요약**' 으로도 나온다.
        # 둘 다 절의 시작으로 본다. 앞엣것만 보면 요약을 0자로 세게 된다.
        m = re.match(r"^(?:##\s+(?:(\d+)\.|(요약|참고))|\*\*(요약|참고)\*\*\s*$)",
                     line.strip())
        if m:
            cur = m.group(1) or m.group(2) or m.group(3)
            sections.setdefault(cur, 0)
            continue
        if cur and is_prose(line):
            sections[cur] += len(line)

    # 표가 절마다 있는지. 그림이 제자리에 한 번씩 있는지.
    sec_tables, sec_figs, cur2, intab = {}, {}, None, False
    for line in lines:
        s = line.strip()
        m = re.match(r"^(?:##\s+(?:(\d+)\.|(요약|참고)))", s)
        if m:
            cur2 = m.group(1) or m.group(2)
            intab = False
            continue
        if s.startswith("|"):
            if not intab and cur2:
                sec_tables[cur2] = sec_tables.get(cur2, 0) + 1
            intab = True
            continue
        intab = False
        fm = re.match(r"^!\[.*?\]\((.+?)\)", s)
        if fm and cur2:
            sec_figs.setdefault(fm.group(1).replace("\\", "/"), []).append(cur2)

    # 본문의 표가 너무 길면 읽히지 않는다. 쪽을 넘겨 가며 보게 되고,
    # 정작 그 표에서 무엇을 봐야 하는지가 묻힌다. 긴 목록은 참고로 보낸다.
    cur3, n3, start3 = None, 0, 0
    for i, line in enumerate(lines + [""], 1):
        s = line.strip()
        m = re.match(r"^(?:##\s+(?:(\d+)\.|(요약|참고)))", s)
        if m:
            cur3 = m.group(1) or m.group(2)
        if s.startswith("|"):
            if n3 == 0:
                start3 = i
            n3 += 1
            continue
        if n3:
            if n3 > MAX_ROWS_ONE_TABLE and cur3 != "참고":
                problems.append((
                    start3, "표가 너무 길다",
                    f"{n3}행 — 본문의 표는 {MAX_ROWS_ONE_TABLE}행까지다. "
                    f"이만큼 긴 목록은 참고 절로 보내고 본문에서는 "
                    f"'(참고 표 N)' 으로 가리킨다"
                ))
            n3 = 0

    for name, least in MIN_TABLES.items():
        got = sec_tables.get(name, 0)
        if got < least:
            label = name if name in ("요약", "참고") else f"{name}절"
            problems.append((
                0, "표가 모자란다",
                f"{label} 표 {got}개 — 적어도 {least}개는 있어야 한다. "
                f"표는 가독성 배점이 걸린 항목이다. 줄글로 녹이지 말고 표로 둔다"
            ))

    for path, home in FIGURE_HOME.items():
        where = sec_figs.get(path, [])
        if not where:
            problems.append((0, "그림이 빠졌다",
                             f"{path} 가 어디에도 없다. {home}절에 넣는다"))
        elif len(where) > 1:
            problems.append((
                0, "그림을 두 번 썼다",
                f"{path} 가 {', '.join(w + '절' for w in where)} 에 들어갔다. "
                f"{home}절에 한 번만 쓴다"
            ))
        elif where[0] != home:
            problems.append((0, "그림이 엉뚱한 절에 있다",
                             f"{path} 가 {where[0]}절에 있다. {home}절이 제자리다"))

    # 그림 바로 아래에 설명이 있는가. 2판은 그림 2 의 설명을 빠뜨렸는데
    # 번호만 보던 검사기는 '그림 2 가 없다'가 아니라 아무 말도 하지 않았다.
    for i, line in enumerate(lines):
        if not re.match(r"^!\[.*?\]\(.+?\)", line.strip()):
            continue
        tail = [x.strip() for x in lines[i + 1:i + 3]]
        if not any(re.match(r"^\*?그림\s*\d", x) for x in tail):
            problems.append((
                i + 1, "그림 설명이 없다",
                f"{line.strip()[:48]} — 바로 다음 줄에 "
                f"'*그림 N. 제목*' 을 둔다. 없으면 번호 없는 그림이 된다"
            ))

    seen = [f for f in
            (re.match(r"^!\[.*?\]\((.+?)\)", l.strip()) for l in lines) if f]
    seq = [m.group(1).replace("\\", "/") for m in seen]
    want = [f for f in FIGURE_ORDER if f in seq]
    if want != [f for f in seq if f in FIGURE_ORDER]:
        problems.append((
            0, "그림 차례가 뒤집혔다",
            f"{' 다음에 '.join(FIGURE_ORDER)} 순서여야 한다. "
            f"좁혀간 과정을 먼저 보여 주고 고른 것을 뒤에 둔다"
        ))

    for path in sec_figs:
        if path not in FIGURE_HOME:
            problems.append((0, "모르는 그림",
                             f"{path} — 미리 만들어 둔 그림 넉 장 말고는 쓰지 않는다"))

    for name, budget in SECTION_BUDGET.items():
        got = sections.get(name, 0)
        label = name if name in ("요약", "참고") else f"{name}절"
        if got > budget * SECTION_SLACK:
            problems.append((
                0, "절이 너무 길다",
                f"{label} 줄글 {got:,}자 — 목표 {budget:,}자의 {got / budget:.1f}배. "
                f"표와 그림은 그대로 두고 줄글만 줄인다"
            ))
        elif got < budget * SECTION_FLOOR and name not in TABLE_SECTIONS:
            # 초과만 보면 절을 통째로 빼먹은 보고서가 조용히 통과한다.
            problems.append((
                0, "절이 비었다",
                f"{label} 줄글 {got:,}자 — 목표 {budget:,}자의 "
                f"{got / budget * 100:.0f} %뿐이다. 짧게 쓴 것이 아니라 "
                f"빠뜨린 것으로 본다. 그 절이 담아야 할 것을 다시 본다"
            ))

    if table_rows > MAX_TABLE_ROWS:
        problems.append((
            0, "표가 너무 많다",
            f"표 {table_rows}행 — {MAX_TABLE_ROWS}행 아래로. 작은 표는 합치거나 줄글로 바꾼다"
        ))

    # 6-3. 변환에서 조용히 깨지는 것
    #
    # 아래 넷은 python-docx 도 pandoc 도 오류로 알리지 않는다. 종료 코드 0,
    # 경고 0으로 끝나고, 사람이 PDF를 끝까지 넘겨 보아야만 드러난다.

    # (1) 제목 줄은 하나다. 둘이면 Title 스타일이 두 번 찍힌다.
    h1 = [i + 1 for i, ln in enumerate(lines) if ln.startswith("# ")]
    if len(h1) != 1:
        problems.append((
            0, "제목 줄",
            f"'# ' 로 시작하는 줄이 {len(h1)}개 — 제목은 한 줄이다. "
            f"부제는 제목 아래 보통 문단으로 둔다 ({h1}행)"
        ))

    # (2) 표 머리글과 구분선의 칸 수가 같은가.
    #     다르면 표로 읽히지 않고 파이프 문자가 그대로 한 줄에 찍힌다.
    def _cells(row):
        return len(row.strip().strip("|").split("|"))

    table_heads = []
    for i in range(len(lines) - 1):
        head, sep = lines[i].strip(), lines[i + 1].strip()
        if not (head.startswith("|")
                and re.match(r"^\|[\s:|-]*\|?$", sep) and "-" in sep):
            continue
        table_heads.append(i + 1)
        if _cells(head) != _cells(sep):
            problems.append((
                i + 1, "표 구분선",
                f"머리글 {_cells(head)}칸 / 구분선 {_cells(sep)}칸 — "
                "칸 수가 다르면 표가 아니라 파이프 문자 줄이 된다"
            ))

    # (3) 표마다 설명이 붙어 있고, 번호가 1부터 차례로 붙어 있는가.
    #     빠진 설명이 하나 있으면 그 뒤 번호가 모두 밀려, 본문의 '표 N'이
    #     다른 표를 가리킨다.
    cap_re = re.compile(r"^\*(표|그림)\s*(\d+)")
    table_caps = [(i + 1, int(m.group(2)))
                  for i, ln in enumerate(lines)
                  if (m := cap_re.match(ln.strip())) and m.group(1) == "표"]
    # 같은 번호를 위아래에 두 번 적는 일이 잦다. 그것은 변환기가 하나로
    # 줄여 주므로 흠이 아니다. 번호의 가짓수로 센다.
    cap_nums = [n for _, n in table_caps]
    dup = sorted({n for n in cap_nums if cap_nums.count(n) > 1})
    if dup:
        print(f"  알림: 표 설명 {dup} 번이 두 번 적혀 있다. "
              "변환할 때 하나로 줄인다 — 고치지 않아도 된다.")
    uniq = sorted(set(cap_nums))
    if len(uniq) != len(table_heads):
        problems.append((
            0, "표 설명",
            f"표 {len(table_heads)}개 / 설명 {len(uniq)}개 — 설명 없는 표가 "
            "있으면 그 뒤 번호가 밀려 본문의 '표 N'이 다른 표를 가리킨다. "
            "표 바로 아래에 '*표 N. 제목*' 한 줄을 둔다"
        ))
    if uniq and uniq != list(range(1, len(uniq) + 1)):
        problems.append((
            0, "표 번호",
            f"표 번호가 {uniq} 다. 1부터 빠짐없이 이어져야 한다"
        ))

    # (4) 그림 파일이 실제로 있는가. 경로가 틀리면 변환기가 경고 한 줄만
    #     찍고 넘어가, 그림 없는 PDF가 만들어진다.
    report_dir = report.parent
    for m in re.finditer(r"!\[.*?\]\((.+?)\)", text):
        rel = m.group(1)
        if not (report_dir / rel).exists():
            line_no = next((i for i, ln in enumerate(lines, 1) if rel in ln), 0)
            problems.append((
                line_no, "그림 경로",
                f"{rel} — 그 자리에 파일이 없다. 경로는 report.md 가 있는 폴더 "
                "기준이다. 'figures/fig1_route.png' 처럼 적는다"
            ))

    # 6-4. 이 프로젝트가 하지 않기로 한 말
    #
    # ASKCOS는 2단계 세 후보 전부에 BINAP을 넣었다. 두 모델에 같은 성분이
    # 보이는 것은 독립된 확인이 아니므로 '수렴'이라고 쓰지 않는다.
    OVERSTATEMENT = {
        "수렴": "ASKCOS가 모든 후보에 BINAP을 넣었다 — 겹침은 독립된 확인이 아니다",
        "converge": "같은 이유",
        "독립적으로 확인": "두 모델은 서로 독립이 아니다",
    }
    NEGATED = ("않", "아니", "없", "못", "말아야", "금지", "어렵")
    for i, line in enumerate(lines, 1):
        # 부정 여부는 문장 단위로 본다. 줄 단위로 보면 같은 줄 어딘가의
        # '없다' 하나 때문에 바로 옆 문장의 과장이 통째로 빠져나간다.
        for sentence in re.split(r"(?<=[.다])\s+", line):
            for word, why in OVERSTATEMENT.items():
                if word not in sentence:
                    continue
                # "수렴이라고 보기 어렵다"처럼 부정한 문장까지 잡으면,
                # 규칙을 지킨 자리를 위반으로 세는 꼴이 된다.
                if any(n in sentence for n in NEGATED):
                    continue
                problems.append((i, "과장", f"'{word}' — {why}"))

    # 7. 문단 길이
    para, start = [], 0
    for i, line in enumerate(lines + [""], 1):
        if line.strip():
            if not para:
                start = i
            para.append(line)
            continue
        if para:
            body = " ".join(para)
            # 제목, 표, 목록, 인용, 그림, 주석은 문단이 아니다.
            if not body.lstrip().startswith(("#", "|", "-", "*", ">", "![", "<!--", "<")):
                n = len([s for s in re.split(r"(?<=다)\.\s", body) if s.strip()])
                if n > args.max_sentences:
                    problems.append(
                        (start, "문단 길이", f"{n}문장 — {args.max_sentences}문장 이하로")
                    )
            para = []

    # 결과
    print(f"보고서: {args.report}")
    print(f"대조 자료: {args.results}")
    print(f"허용 수치 {len(allowed)}개를 모았다.")
    print(f"줄글 {text_len:,}자 (공백 빼고 {body_chars:,}자) · "
          f"표 {table_rows}행은 분량에서 뺐다")
    if sections:
        print("절별 글자 수 (목표 대비):")
        for name, budget in SECTION_BUDGET.items():
            got = sections.get(name, 0)
            label = name if name in ("요약", "참고") else f"{name}절"
            mark = "  <-- 줄인다" if got > budget * SECTION_SLACK else ""
            print(f"   {label:>4}  {got:>6,} / {budget:>6,}자"
                  f"  ({got / budget:.1f}배){mark}")
    print()

    if not problems:
        print("점검 통과. 지적 사항 없음.")
        return 0

    by_kind = {}
    for line_no, kind, detail in problems:
        by_kind.setdefault(kind, []).append((line_no, detail))

    print(f"지적 사항 {len(problems)}건\n")
    for kind, items in by_kind.items():
        print(f"[{kind}] {len(items)}건")
        for line_no, detail in items[:12]:
            where = f"{line_no}행" if line_no else "전체"
            print(f"   {where}: {detail}")
        if len(items) > 12:
            print(f"   ... 외 {len(items) - 12}건")
        print()

    # 아래 안내는 이 저장소를 관리하는 사람에게 하는 말이다. 보고서를 쓰는
    # 모델이 이 출력을 읽고 SKILL.md를 고치러 가면 안 된다. 스킬은 채점
    # 대상이고, 고치는 일은 사람 몫이다.
    print("보고서를 쓰는 모델에게: SKILL.md와 이 스크립트를 고치지 않는다.")
    print("  위 지적을 보고 report.md 를 한 번 고친다. 고친 뒤 이 검사를 한 번 더")
    print("  돌려 보고, 그래도 남은 지적이 있으면 거기서 멈춘다. 또 고치지 않는다.")
    print("  남은 지적을 사람에게 알리고 docx/pdf 변환까지 마치는 것이 네 몫이다.")
    print("사람에게: 같은 지적이 되풀이되면 보고서 문장이 아니라 SKILL.md의")
    print("  지시를 다듬고 다시 생성한다.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
