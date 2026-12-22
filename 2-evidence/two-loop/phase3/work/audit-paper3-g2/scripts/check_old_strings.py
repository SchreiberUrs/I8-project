"""Check that every quoted 'Old' string of AUDIT-paper3-g2.md section 6 occurs verbatim in the
17:01Z paper snapshot.  Usage: python3 -I -B check_old_strings.py <AUDIT.md> <snapshot-dir>"""
import re, sys
from pathlib import Path
audit = Path(sys.argv[1]).read_text(encoding='utf8'); snap = Path(sys.argv[2])
sec6 = audit.split('## 6. Proposed text corrections')[1].split('## 7.')[0]
texts = {p.name: p.read_text(encoding='utf8') for p in snap.glob('*.tex')}
olds = re.findall(r'Old(?: \(17:01Z\))?: `([^`]+)`', sec6)
also = re.findall(r'replace `([^`]+)` with', sec6) + re.findall(r'(?:Also, its status|Also, row "[^"]*"): `([^`]+)`', sec6)
ok = True
for s in olds + also:
    hits = [n for n, t in texts.items() if s in t]
    print(('OK   ' if hits else 'MISS ') + (','.join(hits) or '-') + ' :: ' + s[:90])
    ok &= bool(hits)
print('ALL FOUND' if ok else 'SOME MISSING', len(olds + also))
