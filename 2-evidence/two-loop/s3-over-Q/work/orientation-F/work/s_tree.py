#!/usr/bin/env python3
"""FOLLOWUP-001, test S3: the same bookkeeping on trees must give the identity (+1).   orientation-F (Fable), 26 Nov 2026.
A tree with n edges and n free vertices in C^5 x R, all edges heat kernels K_T in the canonical form
    K = exp(-Dz.u - w^2) (dw/sqrt(pi)) ^ prod_i (du^i/(2 pi i)),      integrand  prod_e K_e ^ prod_v d^5z_v,   orientation prod_v o_v.
Value = (pi^-1/2)^n (2 pi i)^(-5n) * det(J) * (2i)^(5n) * (Gaussian integrals), J = Jacobian of (w_e, u^1_e..u^5_e)_e w.r.t. (t_v, zbar^1_v..zbar^5_v)_v.
Must be exactly +1 (iterated tree identity).  With the kernel written 'd^5u dw' and the same positive coefficient it is (-1)^n."""
import sys
import numpy as np
from mpmath import mp, mpf, mpc
mp.dps = 30
exec(open(__file__.replace("s_tree.py", "s_sorting.py")).read().split("seed = int")[0].split("exec(")[0])
def detm(rows):
    A = [[mpf(x) for x in r] for r in rows]; n_ = len(A); d = mpf(1)
    for c_ in range(n_):
        piv = max(range(c_, n_), key=lambda i_: abs(A[i_][c_]))
        if abs(A[piv][c_]) < mpf(10) ** -25: return mpf(0)
        if piv != c_: A[c_], A[piv] = A[piv], A[c_]; d = -d
        d *= A[c_][c_]
        for i_ in range(c_ + 1, n_):
            f = A[i_][c_] / A[c_][c_]
            if f:
                for j_ in range(c_, n_): A[i_][j_] -= f * A[c_][j_]
    return d
rng = np.random.default_rng(int(sys.argv[1]))
for n in (1, 2, 3, 4, 5):
    parent = [-1] + [int(rng.integers(-1, v)) for v in range(1, n)]            # vertex v hangs on parent[v] (-1 = root); edge v joins them
    B = [[0] * n for _ in range(n)]
    for e in range(n):
        B[e][e] = int(rng.choice((1, -1)))                                      # random edge orientation
        if parent[e] >= 0: B[e][parent[e]] = -B[e][e]
    T = [mpf(int(t)) / 3 for t in rng.integers(1, 20, size=n)]
    def value(real_first):
        rows = []
        for e in range(n):
            blk = []
            for d in range(6):
                gd = 1 / (2 * mp.sqrt(T[e])) if d == 0 else 1 / (2 * T[e])
                blk.append([gd * B[e][v] if dd == d else 0 for v in range(n) for dd in range(6)])
            rows += blk if real_first else blk[1:] + blk[:1]                    # edge block (w, u1..u5) or (u1..u5, w); columns always (t, zbar1..zbar5) per vertex
        dJ = detm(rows)
        L = [[sum(B[e][a] * B[e][b] / T[e] for e in range(n)) for b in range(n)] for a in range(n)]; dL = detm(L)
        gauss = (mp.pi ** n / (dL / 2 ** n)) ** 5 * mp.pi ** (mpf(n) / 2) / mp.sqrt(dL / 4 ** n)
        return (mp.pi ** (-mpf(n) / 2)) * mpc(0, 2 * mp.pi) ** (-5 * n) * dJ * mpc(0, 2) ** (5 * n) * gauss
    a, b = value(True), value(False)
    print("tree with %d edges: canonical kernel (dw first): %s;   kernel written d^5u dw with the same coefficient: %s" % (n, mp.nstr(a, 10), mp.nstr(b, 10)))
