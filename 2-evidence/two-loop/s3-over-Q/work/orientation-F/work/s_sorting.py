#!/usr/bin/env python3
"""FOLLOWUP-001, test S2: the sorting sign of the forms, by one determinant (no sorting by hand).   orientation-F (Fable), 26 Nov 2026.
usage: python3 s_sorting.py <seed>

The pulled-back form  prod_e [dw_e ^ du^1_e ^ ... ^ du^5_e]  (edge-major; edges in the order (path, position)) on the space of the
13 edge times and the positions (t_v, zbar^1_v .. zbar^5_v) of the 11 free vertices.  Its coefficient of
      prod_{e != e0} dT_e  ^  prod_v [dt_v ^ dzbar^1_v ^ ... ^ dzbar^5_v]           (vertex-major)
is the 78 x 78 Jacobian determinant.  My factorized formula (s_density.py) says it equals   eps * (coefficient of prod_{e != e0} dT_e in
beta_0 ^ beta_1 ^ ... ^ beta_5),  eps = (-1)^(C(6,2) (C(13,2) + C(11,2))) = -1,  with the two-forms beta_i of the single directions at the same point.
Tested at random points for each shape and three choices of e0."""
import sys
import numpy as np
from mpmath import mp, mpf
mp.dps = 50
exec(open(__file__.replace("s_sorting.py", "s_density.py")).read().split("for shape in SHAPES:")[0].split("seed = int")[0])     # imports only
def wedge(A, B):
    out = {}
    for ma, ca in A.items():
        for mb, cb in B.items():
            if ma & mb: continue
            s = 0; t = ma
            while t:
                i = t.bit_length() - 1; t &= ~(1 << i); s += bin(mb & ((1 << i) - 1)).count("1")
            m = ma | mb; out[m] = out.get(m, 0) + (-1) ** s * ca * cb
    return out
def detm(rows):
    A = [[mpf(x) for x in r] for r in rows]; n_ = len(A); d = mpf(1)
    for c_ in range(n_):
        piv = max(range(c_, n_), key=lambda i_: abs(A[i_][c_]))
        if abs(A[piv][c_]) < mpf(10) ** -40: return mpf(0)
        if piv != c_: A[c_], A[piv] = A[piv], A[c_]; d = -d
        d *= A[c_][c_]
        for i_ in range(c_ + 1, n_):
            f = A[i_][c_] / A[c_][c_]
            if f:
                for j_ in range(c_, n_): A[i_][j_] -= f * A[c_][j_]
    return d
seed = int(sys.argv[1]); rng = np.random.default_rng(seed)
for shape in ((1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5)):
    n = [L - 1 for L in shape]; edges = [(a, i) for a in range(3) for i in range(shape[a])]; vid = {}; c = 0
    for a in range(3):
        for i in range(n[a]): vid[(a, i)] = c; c += 1
    B = [[0] * 11 for _ in range(13)]
    for e, (a, i) in enumerate(edges):
        if i > 0: B[e][vid[(a, i - 1)]] += 1
        B[e][10 if i == n[a] else vid[(a, i)]] -= 1
    T = [mpf(int(t)) / 7 for t in rng.integers(3, 40, size=13)]; zeta = [[mpf(int(t)) / 5 for t in rng.integers(-9, 10, size=11)] for _ in range(6)]      # direction 0 real, 1..5 complex
    g = [[1 / (2 * mp.sqrt(t)) for t in T]] + [[1 / (2 * t) for t in T]] * 5; gp = [[-1 / (4 * t ** mpf(1.5)) for t in T]] + [[-1 / (2 * t * t) for t in T]] * 5
    minors = {(e1, e2): detm([B[e] for e in range(13) if e not in (e1, e2)]) for e1 in range(13) for e2 in range(e1 + 1, 13)}
    form = None; v = []
    for d in range(6):
        vd = [sum(B[e][j] * zeta[d][j] for j in range(11)) for e in range(13)]; v.append(vd); G = 1
        for e in range(13): G *= g[d][e]
        b = {(1 << e1) | (1 << e2): (-1) ** (e1 + e2 - 1) * vd[e1] * vd[e2] * gp[d][e1] * gp[d][e2] * G / (g[d][e1] * g[d][e2]) * md for (e1, e2), md in minors.items() if md != 0}
        form = b if form is None else wedge(form, b)
    full = (1 << 13) - 1; res = []
    for e0 in (0, 5, 12):
        cols = [("T", e) for e in range(13) if e != e0] + [("z", vtx, d) for vtx in range(11) for d in range(6)]; rows = []
        for e in range(13):
            for d in range(6):                      # function g_d(T_e) * (B zeta_d)_e
                rows.append([(gp[d][e] * v[d][e] if col[1] == e else 0) if col[0] == "T" else (g[d][e] * B[e][col[1]] if col[2] == d else 0) for col in cols])
        dj = detm(rows); comp = form.get(full & ~(1 << e0), mpf(0)); res.append(dj / comp)
    print("shape %s: Jacobian determinant / coefficient of the factorized form, for e0 = 0, 5, 12: %s" % (shape, ", ".join(mp.nstr(r, 12) for r in res)), flush=True)
