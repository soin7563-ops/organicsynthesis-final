"""보고서 마크다운을 Word 문서로 바꾸고, 가능하면 PDF까지 만든다.

Solar가 쓴 report.md를 읽어 report.docx를 만든다. 쪽 번호와 머리글을 넣고,
표와 그림을 자리에 맞춰 넣는다. 그림 아래에는 번호와 제목을 단다.

PDF는 Word가 설치되어 있으면 함께 만든다. 없으면 docx만 만들고 넘어간다.
PDF가 없다고 실패로 보지 않는다.

사용법:
    python md_to_docx.py --md report/report.md --out report/report.docx
"""

import argparse
import re
import sys
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

# 20쪽 제한은 공지의 하드 조건이다. 기본 서식으로 넘치면 --compact 로
# 글꼴과 줄간격만 조인다. 보고서 글은 건드리지 않는다.
BODY_SIZE = 10.5
LINE_SPACING = 1.20      # 1.45 -> 1.30 -> 1.20. 그 아래는 한글이 답답해진다.
PAGE_LIMIT = 20

# 표. 격자를 전부 긋지 않는다. 머리글 아래와 표 끝에만 선을 두고 세로줄은
# 없앤다. 칸 폭을 정해 두지 않으면 Word 가 제멋대로 나눠 줄바꿈이 어긋난다.
TABLE_SIZE = 9.0
TABLE_WIDTH_CM = 17.0
RULE = "595959"          # 머리글 아래·표 끝의 선
HAIRLINE = "D9D9D9"      # 행과 행 사이의 옅은 선
HEAD_FILL = "F2F2F2"

BODY_FONT = "맑은 고딕"
MONO_FONT = "Consolas"
INK = RGBColor(0x1A, 0x1A, 0x1A)
MUTED = RGBColor(0x6B, 0x6B, 0x6B)

# 변환하면서 찾지 못한 그림. 끝에 모아서 알린다.
MISSING_IMAGES = []

# 표와 그림의 설명 줄. '*표 1. ...*' 또는 '*그림 1. ...*' 한 줄짜리.
# 이것을 알아보지 못하면 별표가 그대로 본문에 찍힌다.
CAPTION_RE = re.compile(r"\*((?:표|그림)\s*\d+[.)]?\s.*?)\*")


def set_font(run, name=BODY_FONT, size=None, bold=False, color=INK, italic=False):
    run.font.name = name
    run.font.size = Pt(BODY_SIZE if size is None else size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = color
    # 한글은 동아시아 글꼴 설정을 따로 해 주어야 한다.
    run._element.rPr.rFonts.set(qn("w:eastAsia"), name)


def add_field(paragraph, instruction):
    """쪽 번호처럼 Word가 계산하는 항목을 넣는다."""
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = instruction
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    for el in (begin, instr, end):
        run._r.append(el)
    return run


def setup_page(doc, title):
    section = doc.sections[0]
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    # 20쪽 제한이 빠듯하다. 보고서에 흔한 2.0 cm로 둔다. 더 좁히면 읽기
    # 불편해지므로 여기까지만 한다.
    for attr in ("top_margin", "bottom_margin"):
        setattr(section, attr, Cm(2.0))
    for attr in ("left_margin", "right_margin"):
        setattr(section, attr, Cm(2.0))

    header = section.header.paragraphs[0]
    header.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    set_font(header.add_run(title), size=8.5, color=MUTED)

    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_field(footer, "PAGE")
    for run in footer.runs:
        set_font(run, size=9, color=MUTED)


def add_heading(doc, text, level):
    sizes = {1: 16, 2: 13, 3: 11.5}
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(16 if level <= 2 else 10)
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.keep_with_next = True
    set_font(p.add_run(text), size=sizes.get(level, 11), bold=True)
    return p


def add_body(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(7)
    p.paragraph_format.line_spacing = LINE_SPACING
    # **굵게** 표기만 처리한다. 나머지 기호는 그대로 둔다.
    for i, chunk in enumerate(re.split(r"\*\*(.+?)\*\*", text)):
        if chunk:
            set_font(p.add_run(chunk), bold=(i % 2 == 1))
    return p


def add_bullet(doc, text, ordered=False):
    p = doc.add_paragraph(style="List Number" if ordered else "List Bullet")
    p.paragraph_format.space_after = Pt(3)
    for i, chunk in enumerate(re.split(r"\*\*(.+?)\*\*", text)):
        if chunk:
            set_font(p.add_run(chunk), bold=(i % 2 == 1))
    return p


def _border(el, edge, color, size=8):
    """칸 한쪽에 선을 긋는다. size 는 1/8 pt 단위다."""
    tcPr = el.get_or_add_tcPr()
    borders = tcPr.find(qn("w:tcBorders"))
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tcPr.append(borders)
    for old_edge in borders.findall(qn(f"w:{edge}")):
        borders.remove(old_edge)
    line = OxmlElement(f"w:{edge}")
    line.set(qn("w:val"), "single" if color else "nil")
    line.set(qn("w:sz"), str(size))
    line.set(qn("w:color"), color or "auto")
    borders.append(line)


def _shade(el, color):
    tcPr = el.get_or_add_tcPr()
    sh = OxmlElement("w:shd")
    sh.set(qn("w:val"), "clear")
    sh.set(qn("w:fill"), color)
    tcPr.append(sh)


# 9 pt 에서 글자 하나가 차지하는 폭(cm). 한글은 ASCII 의 두 배쯤 된다.
# 대문자는 소문자보다 넓어서 'ASKCOS' 가 한 글자 차이로 끊겼다. 넉넉히 잡는다.
CH_KO, CH_EN = 0.34, 0.20
CELL_PAD = 0.50          # 칸 좌우 안쪽 여백
TOKEN_SAFETY = 1.10      # 낱말이 끊기지 않게 두는 여유


# 너비 0 공백. 여기서 줄을 바꿔도 된다고 Word 에게 알리는 글자이며 찍히지
# 않는다. 'aryl_thioether_formation_from_aryl_iodide' 같은 기계 식별자는
# 공백이 없어서, 칸보다 길면 Word 가 글자 한가운데를 끊는다. 실제로
# 'from_a / ryl_iodide' 로 갈라졌다. 밑줄 뒤에서 끊기게 한다.
ZWSP = "\u200b"


def breakable(s):
    """기계 식별자가 단어 한가운데서 끊기지 않게 밑줄 뒤에 숨은 틈을 둔다."""
    return s.replace("_", "_" + ZWSP) if "_" in s else s


def _text_cm(s):
    """글이 한 줄로 차지하는 폭을 cm 로 어림한다."""
    s = s.replace(ZWSP, "")          # 숨은 틈은 폭이 없다
    ko = sum(1 for c in s if ord(c) > 0x2000)
    return ko * CH_KO + (len(s) - ko) * CH_EN


def _col_widths(rows, total_cm):
    """칸 폭을 정한다. 폭을 안 정하면 Word 가 제멋대로 나눠 줄바꿈이 어긋난다.

    두 가지를 함께 지킨다.
      - 머리글은 한 줄에 들어가야 한다. 머리글이 접히면 표가 지저분해진다.
      - 내용이 긴 칸이 넓어야 하되, 혼자 표를 다 먹으면 안 된다.
    그래서 길이를 그대로 쓰지 않고 0.6 제곱으로 눌러 차이를 좁힌다.
    """
    n = len(rows[0])
    need = [max(_text_cm(r[c]) if c < len(r) else 0 for r in rows) + CELL_PAD
            for c in range(n)]

    # 바닥은 '끊을 수 없는 낱말' 로 잡는다. 머리글만 보면 'ASKCOS' 가
    # 'ASKC / OS' 로, '0.050250' 이 '0.0502 / 50' 으로 쪼개진다. 한 낱말이
    # 줄 중간에서 끊기면 표가 아니라 사고로 보인다.
    def longest_token(c):
        best = 0.0
        for r in rows:
            if c >= len(r):
                continue
            for tok in r[c].split():
                best = max(best, _text_cm(tok))
        return best

    # 바닥은 낱말 하나가 들어갈 폭이면 된다. 머리글 전체를 한 줄에 넣으려
    # 들면 ('Yield-BERT 적용' 같은 것) 바닥의 합이 표 폭을 넘어 모든 칸이
    # 눌리고, 정작 긴 칸이 일곱 줄로 늘어난다. 머리글은 접혀도 된다.
    floor = [longest_token(c) * TOKEN_SAFETY + CELL_PAD for c in range(n)]
    # 한 칸이 표를 독차지하지 않도록 바닥에도 천장을 둔다.
    floor = [min(f, total_cm / n * 2.2) for f in floor]
    if sum(floor) > total_cm:        # 칸이 너무 많으면 바닥을 고르게 줄인다
        k = total_cm / sum(floor)
        floor = [f * k for f in floor]

    # 먼저 모든 칸에 바닥을 깔고, 남은 폭을 '더 필요한 만큼' 에 비례해 나눈다.
    # 길이에 그냥 비례시키면 긴 칸이 표를 독차지하고, 제곱으로 누르면 반대로
    # 긴 칸이 좁아져 줄이 일곱 개로 늘어난다. 이 방식은 둘 다 피한다.
    extra = [max(nd - f, 0.0) for nd, f in zip(need, floor)]
    spare = total_cm - sum(floor)
    if spare <= 0 or sum(extra) <= 0:
        widths = list(floor)
    else:
        widths = [f + spare * e / sum(extra) for f, e in zip(floor, extra)]
    scale = total_cm / sum(widths)
    return [w * scale for w in widths]


def add_rich(para, text, size):
    """칸 안의 '**굵게**' 와 '`코드`' 를 살려 넣는다.

    이 처리가 없으면 별표가 글자 그대로 찍힌다.
    """
    for part in re.split(r"(\*\*.+?\*\*|`[^`]+`)", text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            set_font(para.add_run(breakable(part[2:-2])), size=size, bold=True)
        elif part.startswith("`") and part.endswith("`"):
            set_font(para.add_run(breakable(part[1:-1])), name=MONO_FONT, size=size - 0.5)
        else:
            set_font(para.add_run(breakable(part)), size=size)


def _keep_rows_whole(table):
    """표가 쪽을 넘어갈 때를 대비한다.

    - 머리글 줄은 다음 쪽에도 다시 찍는다. 안 그러면 넘어간 쪽에서 어느
      칸이 무엇인지 알 수 없다.
    - 한 줄이 쪽 경계에서 반으로 잘리지 않게 한다.
    """
    head = table.rows[0]._tr.get_or_add_trPr()
    mark = OxmlElement("w:tblHeader")
    mark.set(qn("w:val"), "true")
    head.append(mark)
    for row in table.rows:
        no_split = OxmlElement("w:cantSplit")
        row._tr.get_or_add_trPr().append(no_split)


def add_table(doc, rows):
    header, body = rows[0], rows[1:]
    table = doc.add_table(rows=len(rows), cols=len(header))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False

    widths = _col_widths(rows, TABLE_WIDTH_CM)
    last = len(rows) - 1
    for r, row in enumerate(rows):
        for c in range(len(header)):
            cell = table.cell(r, c)
            cell.width = Cm(widths[c])
            cell.text = ""
            para = cell.paragraphs[0]
            para.paragraph_format.space_before = Pt(2)
            para.paragraph_format.space_after = Pt(2)
            para.paragraph_format.line_spacing = 1.15
            value = row[c] if c < len(row) else ""
            if r == 0:
                set_font(para.add_run(value), size=TABLE_SIZE, bold=True)
            else:
                add_rich(para, value, TABLE_SIZE)

            # 세로줄은 긋지 않는다. 가로선만으로 칸이 충분히 읽힌다.
            tc = cell._tc
            _border(tc, "left", None)
            _border(tc, "right", None)
            if r == 0:
                _shade(tc, HEAD_FILL)
                _border(tc, "top", RULE, 8)
                _border(tc, "bottom", RULE, 8)
            else:
                _border(tc, "top", HAIRLINE, 4)
                _border(tc, "bottom", RULE if r == last else HAIRLINE,
                        8 if r == last else 4)
    _keep_rows_whole(table)
    return table


def add_caption(doc, text, space_after=12):
    """표와 그림의 설명 줄. 본문보다 작게, 흐리게, 가운데로 둔다."""
    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    cap.paragraph_format.space_after = Pt(space_after)
    set_font(cap.add_run(text), size=9, color=MUTED)
    return cap


def add_image(doc, path, caption, width_cm=17.0):
    if not Path(path).exists():
        # 그림이 빠진 PDF를 모르고 제출하는 일이 없도록 크게 알린다.
        print(f"  !! 그림을 찾지 못했다 — {path}")
        print(f"     마크다운의 경로는 report.md 가 있는 폴더 기준이다. "
              f"'figures/fig1_route.png' 처럼 적는다.")
        add_caption(doc, f"[그림 없음: {Path(path).name}]")
        MISSING_IMAGES.append(Path(path).name)
        return
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(path), width=Cm(width_cm))
    if caption:
        add_caption(doc, caption)


def read_caption(lines, i, require_star=True):
    """설명 줄 '*표 1. ...*' 을 읽어 (글, 다음 줄 번호)로 돌려준다.

    두 줄로 넘어간 설명도 한 덩어리로 묶는다. 설명이 아니면 (None, i)다.
    require_star=False 는 그림 바로 아래 줄에만 쓴다. 별표 없이 '그림 1.'로
    시작해도 설명으로 본다. 본문에서는 쓰지 않는다. "표 3에서 보듯"으로
    시작하는 보통 문단까지 설명으로 삼키기 때문이다.
    """
    head = lines[i].strip()
    pattern = r"\*(?:표|그림)\s*\d" if require_star else r"\*?(?:표|그림)\s*\d"
    if not re.match(pattern, head):
        return None, i
    buf, j = [], i
    while j < len(lines) and lines[j].strip():
        buf.append(lines[j].strip())
        closed = lines[j].rstrip().endswith("*")
        j += 1
        if closed:
            break
    return " ".join(buf).strip().strip("*").strip(), j


def parse_table_block(lines, i):
    """마크다운 표를 읽어 행 목록으로 돌려준다."""
    rows = []
    while i < len(lines) and lines[i].lstrip().startswith("|"):
        cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
        if not all(re.fullmatch(r":?-{2,}:?", c) for c in cells if c):
            rows.append(cells)
        i += 1
    return rows, i


def dedupe_captions(lines):
    """같은 번호의 표·그림 설명이 두 번 들어갔으면 하나만 남긴다.

    설명을 표 위에도 쓰고 아래에도 쓰면 PDF 에 같은 줄이 두 번 찍힌다.
    번호가 같은 것끼리 묶어 더 자세한 쪽(긴 쪽)을 남기고, 길이가 같으면
    뒤엣것을 남긴다. 스킬이 설명을 표 바로 아래에 두라고 했기 때문이다.
    보고서의 글은 지우지 않는다. 겹친 설명만 지운다.
    """
    blocks, i = [], 0
    while i < len(lines):
        m = re.match(r"^\*(표|그림)\s*(\d+)", lines[i].strip())
        if not m:
            i += 1
            continue
        j, buf = i, []
        while j < len(lines) and lines[j].strip():
            buf.append(lines[j].strip())
            closed = lines[j].rstrip().endswith("*")
            j += 1
            if closed:
                break
        blocks.append((i, j, m.group(1), int(m.group(2)), len(" ".join(buf))))
        i = j

    groups = {}
    for b in blocks:
        groups.setdefault((b[2], b[3]), []).append(b)

    drop, removed = set(), 0
    for group in groups.values():
        if len(group) < 2:
            continue
        keep = max(group, key=lambda b: (b[4], b[0]))
        for b in group:
            if b is not keep:
                drop.update(range(b[0], b[1]))
                removed += 1
    if removed:
        print(f"  겹친 표·그림 설명 {removed}개를 지웠다 (같은 번호가 두 번 나왔다)")
    return [ln for k, ln in enumerate(lines) if k not in drop]


def convert(md_path, out_path, base_dir, title):
    # utf-8-sig로 읽어 파일 맨 앞의 BOM을 떼어 낸다. BOM이 남으면 첫 제목에
    # 보이지 않는 문자가 섞여 들어간다.
    lines = dedupe_captions(
        Path(md_path).read_text(encoding="utf-8-sig").splitlines())
    doc = Document()
    setup_page(doc, title)

    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            i += 1
            continue

        # 그림
        m = re.match(r"!\[(.*?)\]\((.+?)\)", stripped)
        if m:
            caption, rel = m.group(1), m.group(2)
            i += 1
            # 바로 아래 줄이 '그림 N.'으로 시작하면 그것을 설명으로 쓴다.
            # 빈 줄이 한 줄 끼어 있어도 설명으로 본다.
            at = i + 1 if (i < len(lines) and not lines[i].strip()) else i
            if at < len(lines):
                found, after = read_caption(lines, at, require_star=False)
                if found:
                    caption, i = found, after
            add_image(doc, (Path(base_dir) / rel).resolve(), caption)
            continue

        # 제목
        m = re.match(r"(#{1,4})\s+(.*)", stripped)
        if m:
            add_heading(doc, m.group(2).strip(), len(m.group(1)))
            i += 1
            continue

        # 표
        if stripped.startswith("|"):
            rows, i = parse_table_block(lines, i)
            if rows:
                # 표 앞에 숨 쉴 자리를 둔다. 본문 크기의 빈 문단을 쓰면
                # 틈이 너무 벌어지므로 작은 문단 하나로 대신한다.
                gap = doc.add_paragraph()
                gap.paragraph_format.space_after = Pt(0)
                set_font(gap.add_run(""), size=4)
                add_table(doc, rows)
            continue

        # 표·그림 설명. 이 가지가 없으면 '*표 1. ...*' 의 별표가 본문 크기로
        # 그대로 찍힌다. 표 가지 바로 뒤에 두어야 한다.
        caption, after = read_caption(lines, i)
        if caption:
            add_caption(doc, caption, space_after=10)
            i = after
            continue

        # 목록
        m = re.match(r"[-*]\s+(.*)", stripped)
        if m:
            add_bullet(doc, m.group(1))
            i += 1
            continue
        m = re.match(r"\d+\.\s+(.*)", stripped)
        if m:
            add_bullet(doc, m.group(1), ordered=True)
            i += 1
            continue

        # 구분선
        if re.fullmatch(r"-{3,}|\*{3,}", stripped):
            i += 1
            continue

        # 본문. 이어지는 줄을 한 문단으로 묶는다.
        buf = [stripped]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(
            r"(#{1,4}\s|\||[-*]\s|\d+\.\s|!\[)", lines[i].strip()
        ):
            buf.append(lines[i].strip())
            i += 1
        add_body(doc, " ".join(buf))

    doc.save(out_path)
    print(f"저장: {out_path}")
    return out_path


def count_pages(docx_path):
    """쪽수만 센다. PDF 도 만들 때는 쓰지 않는다 ― 그때는 to_pdf 가 함께 센다.

    Word 를 두 번 띄웠다 닫으면 두 번째 호출이 실패한다. 그래서 둘을 한
    번의 Word 실행 안에서 끝낸다.
    """
    return _in_word(docx_path, export_pdf=False)[0]


def _in_word(docx_path, export_pdf):
    """Word 를 한 번만 띄워 쪽수를 세고, 필요하면 PDF 까지 내보낸다.

    돌려주는 값은 (쪽수·낱말수 또는 None, PDF 경로 또는 None).
    """
    docx_path = Path(docx_path)
    pdf_path = docx_path.with_suffix(".pdf")
    try:
        import win32com.client
    except ImportError:
        print("  pywin32 가 없다: 쪽수도 PDF 도 건너뛴다")
        return None, None

    word = doc = None
    stat = out_pdf = None
    try:
        word = win32com.client.Dispatch("Word.Application")
        word.Visible = False
        doc = word.Documents.Open(str(docx_path.resolve()))
        doc.Repaginate()
        stat = (doc.ComputeStatistics(2),   # 2 = wdStatisticPages
                doc.ComputeStatistics(0))   # 0 = wdStatisticWords
        if export_pdf:
            doc.Fields.Update()   # 쪽 번호 같은 필드를 갱신한 뒤 내보낸다
            doc.ExportAsFixedFormat(str(pdf_path.resolve()), 17)
            out_pdf = pdf_path
            print(f"저장: {pdf_path}")
    except Exception as exc:
        print(f"  Word 작업 실패: {exc}")
    finally:
        if doc is not None:
            try:
                doc.Close(False)
            except Exception:
                pass
        if word is not None:
            try:
                word.Quit()
            except Exception:
                pass
    return stat, out_pdf


def to_pdf(docx_path):
    """Word가 있으면 PDF로 내보낸다. 없으면 조용히 넘어간다."""
    pdf_path = Path(docx_path).with_suffix(".pdf")
    try:
        import win32com.client
    except ImportError:
        print("  PDF 변환 건너뜀: pywin32가 없다")
        return None
    word = None
    try:
        word = win32com.client.Dispatch("Word.Application")
        word.Visible = False
        document = word.Documents.Open(str(Path(docx_path).resolve()))
        # 쪽 번호 같은 필드를 갱신한 뒤 내보낸다.
        document.Fields.Update()
        document.ExportAsFixedFormat(str(pdf_path.resolve()), 17)
        document.Close(False)
        print(f"저장: {pdf_path}")
        return pdf_path
    except Exception as exc:
        print(f"  PDF 변환 건너뜀: {exc}")
        return None
    finally:
        if word is not None:
            try:
                word.Quit()
            except Exception:
                pass


def main():
    parser = argparse.ArgumentParser("md_to_docx")
    parser.add_argument("--md", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--title", default="AI 신약 유기합성 기말 프로젝트")
    parser.add_argument("--no-pdf", action="store_true")
    parser.add_argument("--compact", action="store_true",
                        help="20쪽을 넘을 때. 글꼴 10pt, 줄간격 1.10으로 조인다")
    args = parser.parse_args()

    global BODY_SIZE, LINE_SPACING
    if args.compact:
        # 한 번 어긋났던 자리다. 기본 줄간격을 1.45 에서 1.20 까지 줄이는
        # 동안 여기만 1.30 으로 남아 있어서, --compact 가 오히려 줄간격을
        # 늘렸다. 조이라고 했는데 더 느슨해지면 알아차리기 어렵다.
        BODY_SIZE = min(10.0, BODY_SIZE)
        LINE_SPACING = min(1.10, LINE_SPACING)
        print(f"조인 서식으로 만든다 ({BODY_SIZE}pt / 줄간격 {LINE_SPACING})")

    md = Path(args.md)
    if not md.exists():
        print(f"보고서 파일이 없다: {md}")
        return 1
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    convert(md, out, md.parent, args.title)

    # 쪽수는 Word 에게 물어본다. 20쪽은 공지의 하드 조건이라 어림하면 안 된다.
    # 쪽수 세기와 PDF 내보내기를 한 번의 Word 실행 안에서 끝낸다. Word 를
    # 두 번 띄웠다 닫으면 두 번째가 실패한다.
    stat, _ = _in_word(out, export_pdf=not args.no_pdf)
    if stat:
        pages, words = stat
        print(f"쪽수 {pages}쪽 / 낱말 {words:,}개  (상한 {PAGE_LIMIT}쪽)")
        if pages > PAGE_LIMIT:
            over = pages - PAGE_LIMIT
            print(f"  !! {over}쪽 넘었다.")
            if not args.compact:
                print("     먼저 --compact 를 붙여 다시 돌려 본다. 글은 그대로 두고")
                print("     글꼴과 줄간격만 조인다. 보통 두세 쪽이 줄어든다.")
            else:
                print("     조인 서식으로도 넘쳤다. 보고서를 줄여야 한다.")
                print("     보고서 글을 직접 고치지 말고 SKILL.md의 분량 지시를")
                print("     다듬어 다시 생성한다.")
    else:
        print("쪽수를 세지 못했다 (Word 없음). docx 를 열어 직접 확인한다.")

    if MISSING_IMAGES:
        # 그림이 빠진 보고서는 가독성 30점의 근거가 통째로 사라진 보고서다.
        # 조용히 끝내지 않는다.
        print(f"\n!! 그림 {len(MISSING_IMAGES)}장을 넣지 못했다: "
              f"{', '.join(MISSING_IMAGES)}")
        print("   report.md 의 그림 경로를 'figures/<이름>.png' 로 고치고 다시 돌린다.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
