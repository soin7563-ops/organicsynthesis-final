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
LINE_SPACING = 1.45
PAGE_LIMIT = 20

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


def add_table(doc, rows):
    header, body = rows[0], rows[1:]
    table = doc.add_table(rows=len(rows), cols=len(header))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for c, cell_text in enumerate(header):
        cell = table.cell(0, c)
        cell.text = ""
        set_font(cell.paragraphs[0].add_run(cell_text), size=9, bold=True)
    for r, row in enumerate(body, 1):
        for c in range(len(header)):
            cell = table.cell(r, c)
            cell.text = ""
            value = row[c] if c < len(row) else ""
            set_font(cell.paragraphs[0].add_run(value), size=9)
    doc.add_paragraph().paragraph_format.space_after = Pt(4)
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
                        help="20쪽을 넘을 때. 글꼴 10pt, 줄간격 1.30으로 조인다")
    args = parser.parse_args()

    global BODY_SIZE, LINE_SPACING
    if args.compact:
        BODY_SIZE, LINE_SPACING = 10.0, 1.30
        print("조인 서식으로 만든다 (10pt / 줄간격 1.30)")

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
