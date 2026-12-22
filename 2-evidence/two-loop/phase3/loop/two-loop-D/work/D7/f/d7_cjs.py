"""Track D, INSTR-D-0007: the CJS combination  Sigma_CJS = a^2 S11 - a b S12 + b^2 S22  at a = b = 12, i.e. 144 (S11 - S12 + S22),
from the assembled totals of the three separately transverse pieces (assembly is linear in the numerators, and the three pieces
share the per-graph scale and sign; d7_cjs_check.py checks 2^(1+nC) brute(1,1) = [P1P1] - [P1P2] + [P2P2] pointwise).
Inputs: d5_assemble_p1p1_<case>_<mode>.json (D5), d6_assemble_p1p2_<case>_<mode>.json (D6), d7_assemble_p2p2_<case>_<mode>.json.
Writes d7_assemble_cjs_<case>_<mode>.json in the assembly format (so d7_limits.py cjs_<case> applies).
Run: python3 -B d7_cjs.py CASE MODE   (MODE: S or Q_1o7)"""
import sys, json, hashlib
from fractions import Fraction
case, mode = sys.argv[1], sys.argv[2]
src = [(1, f'd5_assemble_p1p1_{case}_{mode}.json'), (-1, f'd6_assemble_p1p2_{case}_{mode}.json'), (1, f'd7_assemble_p2p2_{case}_{mode}.json')]
tot = {}
for c, fn in src:
    d = json.load(open(fn))['totals']
    for nm, cl in d.items():
        t = tot.setdefault(nm, {})
        for k, v in cl.items():
            x = [Fraction(y) for y in eval(v, {'Fraction': Fraction})] if mode == 'S' else [Fraction(v)]
            old = t.get(k, [Fraction(0)]*len(x))
            t[k] = [a + 144*c*b for a, b in zip(old + [Fraction(0)]*(len(x) - len(old)), x)]
out = {}
for nm, cl in tot.items():
    o = {}
    for k, v in cl.items():
        if any(v): o[k] = str(v) if mode == 'S' else str(v[0])
    out[nm] = o
    print('cjs', case, mode, nm, 'total:', o if o else 0, flush=True)
canon = json.dumps(dict(case='cjs_' + case, mode=mode.split('_')[0], eps='series' if mode == 'S' else mode.split('_')[1].replace('o', '/'), totals=out), sort_keys=True)
open(f'd7_assemble_cjs_{case}_{mode}.json', 'w').write(canon)
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
