# Track D, INSTR-D-0004: quick non-triviality probe (single-graph integrated values, ambient, eps series) for a polarisation choice; run before a full generation. (Sandbox name: t_quick.py)
import sys, numpy as np
exec(open('d4_fast.py').read().rsplit("if __name__ == '__main__':", 1)[0])
from d4_series import S
from d4_assemble import graph_value
from d4_ibp import Ctx
from d4_moments import Scheme
for case in ('gauge1', 'control'):
    H, ms = case_H2(case); PR = [1048573, 1048549]
    Fs = {p: Fast(p, H, ms) for p in PR}
    for g in [('x', 'y', None), ('A', 'B', None)]:
        ins, A, B, C = build(g); MAP = family_map(A+B+C); d = degree(ins); pts = simplex(d); P = np.array(pts)
        per = [interpolate({pt: int(v) for pt, v in zip(pts, np.concatenate([evaluate_fast(Fs[p], ins, A, B, C, MAP, P[i:i+256]) for i in range(0, len(P), 256)]))}, d, p) for p in PR]
        keys = set().union(*[set(x) for x in per]); poly = {m: crt_sym([x.get(m, 0) for x in per], PR) for m in keys}
        gram = spectator_to_gram({m: c for m, c in poly.items() if c})
        gr = dict(index=MAP[2], sign=1, scale=1, poly=[[list(m), str(c)] for m, c in gram.items()])
        eps = S([0, 1])
        print(case, g, {k: v for k, v in graph_value(gr, Scheme('ambient', eps), Ctx(eps)).items()}, flush=True)
