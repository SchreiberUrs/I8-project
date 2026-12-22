"""Track D, INSTR-D-0005 (D5.2): (i) consistency of the 11-variable generator with D4: for gauge1 (no e3 polarisation), the
x|y and x|A numerators must equal D4's after c11 -> y1^2 + c11, c12 -> y1 y2 + c12, c22 -> y2^2 + c22;
(ii) non-triviality probe: single-graph ambient values (eps series) for the gaugeH polarisations."""
import sys, json, numpy as np
exec(open('d5g_fast.py').read().rsplit("if __name__ == '__main__':", 1)[0])
from math import comb as C
from d4_series import S
from d5g_assemble import graph_value
from d4_ibp import Ctx
from d5g_moments import Scheme
PR = [1048573, 1048549]
def gen(case, g):
    H, ms = case_H2(case); Fs = {p: Fast(p, H, ms) for p in PR}
    ins, A, B, Cc = build(g); MAP = family_map(A + B + Cc); d = degree(ins); pts = simplex(d); P = np.array(pts)
    per = [interpolate({pt: int(v) for pt, v in zip(pts, np.concatenate([evaluate_fast(Fs[p], ins, A, B, Cc, MAP, P[i:i+256]) for i in range(0, len(P), 256)]))}, d, p) for p in PR]
    keys = set().union(*[set(x) for x in per]); poly = {m: crt_sym([x.get(m, 0) for x in per], PR) for m in keys}
    return spectator_to_gram({m: c for m, c in poly.items() if c}), MAP, ins
ok = True
d4 = json.load(open('../../D4/d4_numer_gauge1.json'))['graphs']
for g in [('x', 'y', None), ('x', 'A', None)]:
    gram5, MAP, ins = gen('gauge1', g)
    exp = {}
    for m, c in d4['%s|%s|%s' % g]['poly']:
        c = int(c); head = tuple(m[:6]); a, b, l = m[6:9]
        for i in range(a + 1):
            for j in range(b + 1):
                for r in range(l + 1):
                    key = head + (2*i + j, j + 2*r) + (a - i, b - j, l - r)
                    exp[key] = exp.get(key, 0) + c*C(a, i)*C(b, j)*C(l, r)
    exp = {k_: v for k_, v in exp.items() if v}
    same = (exp == {tuple(k_): v for k_, v in gram5.items()})
    ok &= same; print('gauge1', g, 'D5 generator == D4 (expanded):', same, flush=True)
print('consistency with D4:', ok)
for g in [('x', 'y', None), ('A', 'B', None)]:
    gram, MAP, ins = gen('gaugeH', g)
    gr = dict(index=MAP[2], sign=1, scale=1, poly=[[list(m), str(c)] for m, c in gram.items()])
    eps = S([0, 1])
    print('gaugeH', g, 'terms', len(gram), 'ambient', {k_: str(v) for k_, v in graph_value(gr, Scheme('ambient', eps), Ctx(eps)).items()}, flush=True)
