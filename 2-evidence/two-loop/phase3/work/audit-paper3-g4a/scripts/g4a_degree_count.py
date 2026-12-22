"""G4a audit: structural physical-spinor degree count of the five B11 contact families (recipe level).

Degree rules read off B11_true_contacts.restrict (and the published recipes):
  pair mass (4x4 spinor determinant)            : 4
  d5/d6/d7 augmented minor (4 physical rows)    : 4
  open physical spinor column l[:,k]            : 1
  T = d6 (alternating/square two-row factor)    : 4
  C = d6 * (bil*bil), bil = l^T O l              : 4 + 4 = 8
  X = d6 * l * l  (crossed tensor)               : 6 ; dot(X, DX) = 12
  hook scalar sc = d7*d5                         : 8 ; hook tensor = d7*d5*l*l = 10 ; dot = 20
Weight 20 requires 24 (universal deltas carry the remaining weight 8, cf. scalar family: six masses).
Usage: python3 g4a_degree_count.py <I8-workspace root> <out.json>
"""
import sys, json, zipfile
from pathlib import Path
from collections import Counter
ROOT = Path(sys.argv[1]); OUT = Path(sys.argv[2])
CHI = ROOT / 'work/two-loop/chi9-seven'; SRC = CHI / 'work/source'
ZIPF = ROOT / 'I8-all-order-handoff-20261110.zip'
def read(name):
    f = SRC / ('seven-gram-' + name + '.json')
    if f.is_file(): return json.loads(f.read_bytes()), str(f.relative_to(ROOT))
    with zipfile.ZipFile(ZIPF) as z: return json.loads(z.read('research/work/' + f.name)), 'zip:' + f.name
res = {}
sc = json.loads((CHI / 'SCALAR-CONTACT-BLOCK.json').read_bytes())['patterns']
res['scalar'] = dict(Counter(4 * len(p) for p in sc))
alt = json.loads((CHI / 'ALTERNATING-CONTACT-BLOCK.json').read_bytes())['recipes']
c = Counter()
for kind, pat in alt:
    if kind == 'triples': ti, edges = pat; d = 8 + 4 * len(edges)
    elif kind == 'cross': i, j, edges = pat; d = 8 + 4 + 4 * len(edges)
    elif kind == 'double': i, j, seq, edges = pat; d = 16 + 4 * len(edges)
    else: seq, edges = pat; d = 12 + 4 * len(edges)
    c[(kind, d)] += 1
res['alternating'] = {f'{k}:{d}': n for (k, d), n in c.items()}
sq, src_sq = read('angular-two-square'); c = Counter()
for kind, *args in sq['patterns']:
    if kind == '4T': t, edges = args; d = 4 * len(t) + 4 * len(edges)
    elif kind == 'Y2T2': d = 12 + 8 + 4
    else: d = 24
    c[(kind, d)] += 1
res['square'] = {f'{k}:{d}': n for (k, d), n in c.items()}; res['square_source'] = src_sq
hb, s1 = read('angular-two-hook'); c = Counter()
for a, b, seq, e, f in hb['patterns']: c[('base', 16 + 8)] += 1
for name in ('hook-bridges', 'hook-overlap'):
    rg, s = read(name)
    for small, seq, e, *same in rg['patterns']: c[(name, 20 + 4)] += 1
res['hook'] = {f'{k}:{d}': n for (k, d), n in c.items()}
res['hook_total_recipes'] = sum(c.values())
OUT.write_text(json.dumps(res, indent=1)); print(json.dumps(res))
