import re
from pathlib import Path

report_path = Path("report/report.md")
text = report_path.read_text(encoding="utf-8-sig")
lines = text.splitlines()

# checker와 동일한 로직으로 표 머리글 찾기
table_heads = []
for i in range(len(lines) - 1):
    head = lines[i].strip()
    sep = lines[i + 1].strip()
    if not (head.startswith("|")
            and re.match(r"^\|[\s:|-]*\|?$", sep) and "-" in sep):
        continue
    table_heads.append(i + 1)

# checker와 동일한 로직으로 캡션 찾기
cap_re = re.compile(r"^\*(표|그림)\s*(\d+)")
table_caps = []
for i, ln in enumerate(lines):
    m = cap_re.match(ln.strip())
    if m and m.group(1) == "표":
        table_caps.append((i + 1, int(m.group(2))))

print(f"Checker 인식 표 머리글: {len(table_heads)}개")
print(f"Checker 인식 표 캡션: {len(table_caps)}개")
print()
for idx, line_no in enumerate(table_heads, 1):
    print(f"표 머리글 #{idx} (라인 {line_no}): {lines[line_no-1].strip()[:60]}")
print()
for line_no, cap_num in table_caps:
    print(f"캡션 (라인 {line_no}): {lines[line_no-1].strip()[:60]}")
