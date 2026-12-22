#!/usr/bin/env python3
"""FOLLOWUP-001, test S1: the two-loop density from first principles against the formula of REPORT-pi0-integral.md, pointwise in the 13 edge times.
orientation-F (Fable), 26 Nov 2026.   usage: python3 s_density.py <seed>

First principles (my derivation, NOTES.md): canonical kernel (tree identity in the complex orientation times dt)
    Phi_e = exp(-Dz.u - w^2) (dw/sqrt(pi)) ^ prod_i (du^i/(2 pi i)),   u = Dzbar/(2T), w = Ds/(2 sqrt T),   Phi_e = K_e - dT_e ^ p_e,
    psi = integral over the 11 free vertices of  prod_e Phi_e ^ prod_v d^5z_v  exp(sum k_v.z_v)       (unit numerator; T-forms first),
    psi = c_psi * iota_E(dT_1 ^ ... ^ dT_13)  in the edge order (path, position),  obstruction coefficient = integral of c_psi |d mu| over the projective times.
Sorting the forms and the Gaussian integrals give   psi = -(2 pi i)^(-10) * 2^66 / (pi det(L)^(11/2)) * beta_0 ^ beta_1 ^ ... ^ beta_5,
    L = B^T T^-1 B,  beta_i = the two-form in dT of the block  wedge_e du^i_e  at the saddle zbar* = 2 L^-1 k^i,  beta_0 = its Gaussian mean in the real direction.
Formula to test (pi0):  density (2 pi i)^(-10) * chi * D_Z * (1/(8 pi)) * prod_r x_r^(5 - n_r - 1/2)  w.r.t. dx_A dx_B prod du (positive measure),
    x_r = T_r^-1 / sum T_j^-1,  u = cumulative fractions along the paths,  chi = (-1)^(n_B),  D_Z = det[Z_r (x) k_j],  Z = (1,0),(0,1),(-1,-1).
Output: R = c_psi / (|jacobian of the chart| * formula).  R = +1: the formula holds with its sign in the canonical orientation.  R = -1: opposite sign.
Also: psi is basic (13 components, one unknown); the saddle currents equal y_r + S_{r,e} of the package (sign of the loop momenta)."""
import sys, itertools, math
import numpy as np
from mpmath import mp, mpf, matrix, det as mpdet
mp.dps = 40
seed = int(sys.argv[1]); rng = np.random.default_rng(seed)
SHAPES = ((1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5))

def wedge(A, B):
    out = {}
    for ma, ca in A.items():
        for mb, cb in B.items():
            if ma & mb: continue
            s = 0; t = ma
            while t:                                      # number of pairs (i in A, j in B) with i > j
                i = t.bit_length() - 1; t &= ~(1 << i); s += bin(mb & ((1 << i) - 1)).count("1")
            m = ma | mb; out[m] = out.get(m, 0) + (-1) ** s * ca * cb
    return out

def detm(rows):
    """determinant by elimination with partial pivoting (mpf); exact zero if a column has no pivot above 1e-30"""
    A = [[mpf(x) for x in r] for r in rows]; n_ = len(A); d = mpf(1)
    for c_ in range(n_):
        piv = max(range(c_, n_), key=lambda i_: abs(A[i_][c_]))
        if abs(A[piv][c_]) < mpf(10) ** -30: return mpf(0)
        if piv != c_: A[c_], A[piv] = A[piv], A[c_]; d = -d
        d *= A[c_][c_]
        for i_ in range(c_ + 1, n_):
            f = A[i_][c_] / A[c_][c_]
            if f:
                for j_ in range(c_, n_): A[i_][j_] -= f * A[c_][j_]
    return d

for shape in SHAPES:
    n = [L - 1 for L in shape]; edges = [(a, i) for a in range(3) for i in range(shape[a])]; assert len(edges) == 13
    vid = {}; c = 0
    for a in range(3):
        for i in range(n[a]): vid[(a, i)] = c; c += 1
    HUB2 = 10
    def tail(a, i): return None if i == 0 else vid[(a, i - 1)]
    def head(a, i): return HUB2 if i == n[a] else vid[(a, i)]
    B = [[0] * 11 for _ in range(13)]
    for e, (a, i) in enumerate(edges):
        if tail(a, i) is not None: B[e][tail(a, i)] += 1
        B[e][head(a, i)] -= 1
    T = [mpf(int(t)) / 7 for t in rng.integers(3, 40, size=13)]
    while True:
        k = rng.integers(-3, 4, size=(11, 5)); k[10] = 0; k[9] = 0; k[9] = -k.sum(axis=0)
        DZrows = []
        Z = [(1, 0), (0, 1), (-1, -1)]
        for a in range(3):
            for i in range(n[a]): DZrows.append([Z[a][0] * int(t) for t in k[vid[(a, i)]]] + [Z[a][1] * int(t) for t in k[vid[(a, i)]]])
        DZ = detm(DZrows)
        if abs(DZ) > 0.5: break
    Bm = matrix(B); Tinv = matrix(13, 13)
    for e in range(13): Tinv[e, e] = 1 / T[e]
    Lm = Bm.T * Tinv * Bm; Li = Lm ** -1; detL = detm([[Lm[i_, j_] for j_ in range(11)] for i_ in range(11)])
    minors = {(e1, e2): detm([B[e] for e in range(13) if e not in (e1, e2)]) for e1 in range(13) for e2 in range(e1 + 1, 13)}
    def beta(pairval, g, gp):
        """two-form in dT: sum_{e1<e2} (-1)^(e1+e2-1) pairval(e1,e2) g'_e1 g'_e2 prod_{others} g_e det(B without rows e1, e2)   (edges 0-indexed)"""
        out = {}; G = 1
        for e in range(13): G *= g[e]
        for (e1, e2), mdet in minors.items():
            if mdet == 0: continue
            out[(1 << e1) | (1 << e2)] = (-1) ** (e1 + e2 - 1) * pairval(e1, e2) * gp[e1] * gp[e2] * G / (g[e1] * g[e2]) * mdet
        return out
    gC = [1 / (2 * t) for t in T]; gCp = [-1 / (2 * t * t) for t in T]; gR = [1 / (2 * mp.sqrt(t)) for t in T]; gRp = [-1 / (4 * t ** mpf(1.5)) for t in T]
    form = None; ustar = []
    for i in range(5):
        zb = 2 * (Li * matrix([int(t) for t in k[:, i]])); v = Bm * zb; ustar.append([v[e] / (2 * T[e]) for e in range(13)])
        b = beta(lambda e1, e2: v[e1] * v[e2], gC, gCp); form = b if form is None else wedge(form, b)
    cov = Bm * (2 * Li) * Bm.T
    form = wedge(form, beta(lambda e1, e2: cov[e1, e2], gR, gRp))
    full = (1 << 13) - 1; comp = [form.get(full & ~(1 << e0), mpf(0)) for e0 in range(13)]
    phis = [comp[e0] * (-1) ** e0 / T[e0] for e0 in range(13)]; phi = phis[0]; basic = max(abs(p - phi) for p in phis) / abs(phi)
    c_psi_over = -mpf(2) ** 66 / (mp.pi * detL ** mpf(5.5)) * phi                 # c_psi / (2 pi i)^(-10)
    # the chart (x_A, x_B, cumulative fractions path by path)
    Tr = [sum(T[e] for e, (a, i) in enumerate(edges) if a == r) for r in range(3)]; Sinv = sum(1 / t for t in Tr); x = [1 / (Tr[r] * Sinv) for r in range(3)]
    J = []
    for r in (0, 1):
        J.append([(-(1 if a == r else 0) / (Tr[r] ** 2 * Sinv) + 1 / (Tr[r] * Tr[a] ** 2 * Sinv ** 2)) for (a, i) in edges])
    for r in range(3):
        for j in range(1, n[r] + 1):
            ucum = sum(T[e] for e, (a, i) in enumerate(edges) if a == r and i < j) / Tr[r]
            J.append([((1 if (a == r and i < j) else 0) / Tr[r] - ucum / Tr[r]) if a == r else mpf(0) for (a, i) in edges])
    js = [detm([[row[e] for e in range(13) if e != e0] for row in J]) * (-1) ** e0 / T[e0] for e0 in range(13)]; jj = js[0]
    chi = (-1) ** n[1]; pred_over = chi * DZ / (8 * mp.pi)
    for r in range(3): pred_over *= x[r] ** (5 - n[r] - mpf(0.5))
    R = c_psi_over / (abs(jj) * pred_over)
    # loop momenta: saddle currents against y_r + S_{r,e}
    worst = mpf(0)
    for i in range(5):
        m = []
        for r in range(3):
            S = mpf(0); acc = mpf(0)
            for e, (a, ii) in enumerate(edges):
                if a != r: continue
                acc += T[e] / Tr[r] * S
                if ii < n[r]: S += int(k[vid[(r, ii)], i])
            m.append(acc)
        y = [x[r] * sum(m) - m[r] for r in range(3)]
        for r in range(3):
            S = mpf(0)
            for e, (a, ii) in enumerate(edges):
                if a != r: continue
                worst = max(worst, abs(ustar[i][e] - (y[r] + S)))
                if ii < n[r]: S += int(k[vid[(r, ii)], i])
    print("shape %s: psi basic (relative spread of the 13 components) %.1e;  sign of the chart Jacobian %+d, chi = %+d;  D_Z = %d;  R = %s;  saddle currents - (y + S): max %.1e"
          % (shape, float(basic), int(mp.sign(jj)), chi, int(DZ), mp.nstr(R, 15), float(worst)), flush=True)
