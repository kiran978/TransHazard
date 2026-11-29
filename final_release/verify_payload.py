from pathlib import Path
import hashlib
P=Path(__file__).resolve().parent
for line in (P/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
    h,n=line.split('  ',1)
    assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h, n
print('PASS: all payload hashes match')
