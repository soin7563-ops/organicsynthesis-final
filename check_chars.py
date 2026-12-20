import re

with open('report/report.md', encoding='utf-8') as f:
    text = f.read()

lines = text.split('\n')
body_chars = 0
for line in lines:
    s = line.strip()
    if s.startswith('|---') or (s.startswith('|') and '---' in s):
        continue
    if s.startswith('|') and s.endswith('|') and '---' not in s:
        continue  # 표 데이터 행
    if s.startswith('*그림') or s.startswith('*표'):
        continue
    if s.startswith('![') and s.endswith(')'):
        continue
    if s == '' or s.startswith('#'):
        continue
    body_chars += len(line)

print(f'전체 줄글 글자수: {body_chars}')

# 섹션별
sections = re.split(r'(?=^## )', text, flags=re.MULTILINE)
for sec in sections:
    header = sec.split('\n')[0].strip()
    if not header.startswith('##'):
        continue
    sec_lines = sec.split('\n')
    sec_body = 0
    for line in sec_lines:
        s = line.strip()
        if s.startswith('|---') or (s.startswith('|') and '---' in s):
            continue
        if s.startswith('*그림') or s.startswith('*표'):
            continue
        if s.startswith('![') and s.endswith(')'):
            continue
        if s == '' or s.startswith('#') or s.startswith('##'):
            continue
        sec_body += len(line)
    print(f'{header[:50]:50s}: {sec_body}자')
