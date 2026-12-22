"""G4a audit: recompute the ambient counts dim T <= 2231 and dim H <= 403 from the archive tables.
Paired exterior degrees (4,20), (8,16) count once; the middle degree 12 counts only even Fourier copies
(archive parity import, seven-gram-even-fourier.json). Also reads the raw jet ceilings (4,3,0).
Usage: python3 -I g4a_ambient_counts.py <I8-workspace root> <out.json>
"""
import sys, json, hashlib
from pathlib import Path
ROOT = Path(sys.argv[1]); OUT = Path(sys.argv[2])
A = ROOT / 'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
le = A / 'seven-gram-leading-exact.json'; ef = A / 'seven-gram-even-fourier.json'
ob = ROOT / 'work/two-loop/chi9-seven/work/source/seven-gram-obstruction-types.json'
L = json.loads(le.read_bytes()); E = json.loads(ef.read_bytes()); O = json.loads(ob.read_bytes())
ang = {(a['angular'], a['exterior']): a['dimension'] for a in L['angular']}
mid = {}
for e in E: mid[e['angular']] = mid.get(e['angular'], 0) + e['even_bound'] * e['sections']
T = ang[(2, 4)] + ang[(2, 8)] + mid[2]
H4 = ang[(4, 8)] + mid[4]
H6 = mid[6]
jets = [O[k]['bound'] for k in ('1', '2', '3')]
res = dict(T=T, T_parts=[ang[(2, 4)], ang[(2, 8)], mid[2]], H=H4 + H6, H_parts=[ang[(4, 8)], mid[4], H6], raw_jets=jets,
           inputs={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in (le, ef, ob)})
OUT.write_text(json.dumps(res, indent=1)); print(json.dumps(res))
