"""(D6: copy of d5_assemble.py reading d6_numer_* files; unchanged otherwise.)
Track D, INSTR-D-0005 (D5.1; d4_assemble.py with d5 file names). Assembly of the two-loop background two-point function of one piece
of the gravitino-Pauli/three-form sector from the exact numerators (d4_numer_<case>.json), in each prescription, exact in eps:
  'S' mode: eps as a truncated power series (exact Fraction coefficients through eps^3);
  'Q' mode: eps a fixed rational number (exact).
Result: sum over the 26 graphs, written as  sum_class R_class * prod_j Gamma(j h)^e_j  (h = D/2), with
R_class exact.  Classes: 'fact' = G(1,1)^2-type, 'nest' = G(1,1)G(1,2-h)-type (overall pole at eps -> 0).
Run: python3 -B d6_assemble.py PIECE_CASE MODE [eps]     e.g.  p1p1_gauge1 S   |  p1p1_gauge1 Q 1/7
"""
import json, sys, time, hashlib
from fractions import Fraction as Fr
from d4_series import S as Ser
from d4_ibp import Ctx, F
from d4_moments import Scheme
SCHEMES = ('plane2', 'plane10', 'ambient', 'regmut')
def pmul(A, B):
    out = {}
    for a, va in A.items():
        for b, vb in B.items():
            kk = tuple(x + y for x, y in zip(a, b)); out[kk] = out.get(kk, 0) + va*vb
    return {k: v for k, v in out.items() if v}
Z5 = (0, 0, 0, 0, 0)
def dv(i): t = [0]*5; t[i] = 1; return tuple(t)
U1 = {dv(1): Fr(1, 2), dv(0): Fr(-1, 2), Z5: Fr(-1, 2)}            # u1 = l1.k = (D2 - D1 - 1)/2
U2 = {dv(3): Fr(1, 2), dv(2): Fr(-1, 2), Z5: Fr(-1, 2)}
L12 = {dv(0): Fr(1, 2), dv(2): Fr(1, 2), dv(4): Fr(-1, 2)}          # l1.l2 = (D1 + D3 - D5)/2
def padd(A, B, c=1):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, 0) + c*v
        if not out[k]: del out[k]
    return out
S11 = padd({dv(0): Fr(1)}, pmul(U1, U1), -1)
S22 = padd({dv(2): Fr(1)}, pmul(U2, U2), -1)
S12 = padd(L12, pmul(U1, U2), -1)
_pw = {}
def ppow(name, base, n):
    key = (name, n)
    if key not in _pw:
        out = {Z5: Fr(1)}
        for _ in range(n): out = pmul(out, base)
        _pw[key] = out
    return _pw[key]
_mono = {}
def dpoly(a, b, i, j, l):
    key = (a, b, i, j, l)
    if key not in _mono:
        P = ppow('u1', U1, a)
        for nm, base, n in (('u2', U2, b), ('s11', S11, i), ('s12', S12, j), ('s22', S22, l)):
            P = pmul(P, ppow(nm, base, n))
        _mono[key] = P
    return _mono[key]
def load(case):
    piece, cs = case.split('_', 1)
    d = json.load(open(f'd6_numer_{piece}_{cs}.json'))
    if cs == 'mutation':                           # mutation regenerated only the vertex graphs; others from gauge1
        base = json.load(open(f'd6_numer_{piece}_gauge1.json'))['graphs']
        g = dict(base); g.update(d['graphs']); d['graphs'] = g
    return d
def graph_value(gr, sch, ctx):
    from collections import defaultdict
    P = defaultdict(lambda: 0)
    for m, c in gr['poly']:
        c = int(c); u1, u2 = m[0], m[1]; xe = tuple(m[2:6]); ce = tuple(m[6:9])
        T = sch.transverse(xe, ce)
        for (i, j, l), v in T.items(): P[(u1, u2, i, j, l)] += c*v
    Dp = {}
    for key, c in P.items():
        if not c: continue
        for dm, v in dpoly(*key).items(): Dp[dm] = Dp.get(dm, 0) + c*v
    idx = gr['index']; out = {}
    for dm, c in Dp.items():
        if not c: continue
        a = tuple(idx[t] - dm[t] for t in range(5))
        for cls, v in F(ctx, a).items(): out[cls] = out.get(cls, 0) + c*v
    sc = Fr(gr['sign'], gr['scale'])
    return {k: v*sc for k, v in out.items() if v}
def run(case, eps):
    d = load(case); ctx = Ctx(eps); res = {}
    for nm in SCHEMES:
        sch = Scheme(nm, eps); tot = {}; per = {}
        for key, gr in sorted(d['graphs'].items()):
            gv = graph_value(gr, sch, ctx); per[key] = gv
            for k, v in gv.items(): tot[k] = tot.get(k, 0) + v
        res[nm] = ({k: v for k, v in tot.items() if v}, per)
    return res
def fmt(v): return str(list(v.c)) if isinstance(v, Ser) else str(v)
if __name__ == '__main__':
    case, mode = sys.argv[1], sys.argv[2]
    eps = Ser([0, 1]) if mode == 'S' else Fr(sys.argv[3])
    t0 = time.time(); res = run(case, eps)
    out = {nm: {str(k): fmt(v) for k, v in tot.items()} for nm, (tot, per) in res.items()}
    for nm in SCHEMES: print(case, mode, nm, 'total:', out[nm] if out[nm] else 0, flush=True)
    canon = json.dumps(dict(case=case, mode=mode, eps=str(eps) if mode == 'Q' else 'series', totals=out), sort_keys=True)
    open(f'd6_assemble_{case}_{mode}{"" if mode == "S" else "_" + sys.argv[3].replace("/", "o")}.json', 'w').write(canon)
    print('time %.0fs' % (time.time() - t0), 'result sha256:', hashlib.sha256(canon.encode()).hexdigest())
