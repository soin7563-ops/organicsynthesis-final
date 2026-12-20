import sys
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
with open('report/report.md', 'r', encoding='utf-8-sig') as f:
    lines = f.readlines()
print("라인 33 (index 32):")
print(repr(lines[32]))
print()
print("라인 42 (index 41):")
print(repr(lines[41]))
