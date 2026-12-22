#!/usr/bin/env python3
"""Analytic-moment evaluation of the same labelled term as timing_one_term.py.

Strategy agent B, I8 project, for RESPONSE-001, item 2(b)/3.

The brute-force script integrates the numerator by quadrature (2.4 million
numerator evaluations, 46 s).  Here the same number is obtained exactly
(modulo the same prime) from
  (1) the coefficients of the numerator as a polynomial in the two loop
      offsets u = y_2, w = y_3 (bidegree at most (4,4): 126 x 126 coefficients);
  (2) the Taylor coefficients of the moment generating functions of
      qbar_2, qbar_3 (complete homogeneous polynomials of the accumulated
      momenta), up to degree 8;
  (3) exact Dirichlet moments in x.
Using  u = (x2-1) qbar_2 + x2 qbar_3,  w = x3 qbar_2 + (x3-1) qbar_3  and
E[exp(s.u + t.w)] = Phi_2((x2-1)s + x3 t) Phi_3(x2 s + (x3-1)t).

The script checks that the result equals the brute-force value and reports
the time per term, split into a one-off setup (index tables shared by all
terms) and the per-term part.  Same caveats as timing_one_term.py: the vertex
tensors are an unnormalized reading of the model and the polarizations are
generic; no physical value is computed.
"""
import itertools, time
from fractions import Fraction as Fr
from math import comb, factorial
import numpy as np
import timing_one_term as T1

P = T1.P; inv = T1.inv; fm = T1.fm
mom, pol, eps, E = T1.mom, T1.pol, T1.eps, T1.E
path2, path3, types2, types3, v_mu = T1.path2, T1.path3, T1.types2, T1.types3, T1.v_mu

# ---------------- monomial tables (shared by all terms)
def monos(nv, dmax):
    out = []
    for d in range(dmax + 1):
        for c in itertools.combinations_with_replacement(range(nv), d):
            e = [0] * nv
            for i in c: e[i] += 1
            out.append(tuple(e))
    return out

t_setup = time.time()
M4 = monos(5, 4); I4 = {m: i for i, m in enumerate(M4)}          # 126
M8 = monos(5, 8); I8 = {m: i for i, m in enumerate(M8)}          # 1287
def shift_table(M, I, dmax):
    tab = np.full((5, len(M)), -1, dtype=np.int64)
    for i, m in enumerate(M):
        if sum(m) < dmax:
            for l in range(5):
                e = list(m); e[l] += 1
                tab[l, i] = I[tuple(e)]
    return tab
S4 = shift_table(M4, I4, 4); S8 = shift_table(M8, I8, 8)
def shift(arr, l, S):
    """multiply polynomial(s) (last axis) by variable l; drop terms beyond the truncation degree"""
    out = np.zeros_like(arr)
    ok = S[l] >= 0
    out[..., S[l][ok]] = arr[..., ok]
    return out
# pairs (alpha', alpha'') with total degree <= 4
PAIRS = [(a, b) for a in M4 for b in M4 if sum(a) + sum(b) <= 4]                 # 1001
A1 = np.array([p[0] for p in PAIRS], dtype=np.int64); A2 = np.array([p[1] for p in PAIRS], dtype=np.int64)
sum4 = np.array([I4[tuple(x + y for x, y in zip(a, b))] for a, b in PAIRS], dtype=np.int64)
fact4 = np.array([fm(np.prod([factorial(x + y) for x, y in zip(a, b)])) for a, b in PAIRS], dtype=np.int64)
classes = sorted({(sum(a), sum(b)) for a, b in PAIRS})                             # 15
cls = np.array([classes.index((sum(a), sum(b))) for a, b in PAIRS], dtype=np.int64)
OH = np.zeros((len(PAIRS), len(classes)), dtype=np.int64); OH[np.arange(len(PAIRS)), cls] = 1
enc = lambda X: (X * (9 ** np.arange(5))).sum(axis=-1)
LUT8 = np.full(9 ** 5, -1, dtype=np.int64)
for m, i in I8.items(): LUT8[sum(e * 9 ** k for k, e in enumerate(m))] = i
CB = np.array([[comb(n, k) for k in range(9)] for n in range(9)], dtype=np.int64)
def pair_tables(X):          # X: exponent array (1001,5); returns index of X_P + X_Q in M8 and prod_i C(X_P+X_Q, X_P)
    Ssum = X[:, None, :] + X[None, :, :]
    idx = LUT8[enc(Ssum)]
    bn = np.prod(CB[Ssum, X[:, None, :]], axis=-1) % P
    return idx, bn
IDX2, BN2 = pair_tables(A1)      # alpha' + beta'
IDX3, BN3 = pair_tables(A2)      # alpha'' + beta''
BN = (BN2 * BN3) % P
FW = (fact4[:, None] * fact4[None, :]) % P
def dirichlet(a, b, c): return T1.dirichlet_moment(a, b, c)
XM = np.zeros((len(classes), len(classes)), dtype=np.int64)
for ci, (r, r2) in enumerate(classes):          # (x2-1)^r x2^r2
    for cj, (s, s2) in enumerate(classes):      # x3^s (x3-1)^s2
        tot = Fr(0)
        for i in range(r + 1):
            for j in range(s2 + 1):
                tot += comb(r, i) * (-1) ** (r - i) * comb(s2, j) * (-1) ** (s2 - j) * dirichlet(5, i + r2, s + j)
        XM[ci, cj] = fm(tot)
t_setup = time.time() - t_setup

# ---------------- per-term work
def mgf_coeffs(path):
    """Taylor coefficients (over M8) of E[exp(z.qbar)], qbar = sum_e f_e q_e, f uniform on the 5-simplex."""
    q = np.zeros(5, dtype=np.int64); H = np.zeros(len(M8), dtype=np.int64); H[0] = 1
    for leg in path:                               # edges 1..5 carry accumulated momenta; edge 0 carries zero
        q = q + mom[leg]
        new = H.copy()
        for _ in range(8):                         # new = H + t_e * new, iterated to degree 8
            te_new = np.zeros_like(new)
            for l in range(5):
                if q[l] % P: te_new = (te_new + (int(q[l]) % P) * shift(new, l, S8)) % P
            new = (H + te_new) % P
        H = new
    degs = np.array([sum(m) for m in M8])
    w = np.array([fm(Fr(factorial(5), factorial(5 + d))) for d in range(9)], dtype=np.int64)
    return (H * w[degs]) % P

def chain_poly(path, types):
    """5x5 matrix of polynomials (over M4) in the path offset y, as in T1.numerators."""
    C = np.zeros((5, 5, len(M4)), dtype=np.int64); C[np.arange(5), np.arange(5), 0] = 1
    q = np.zeros(5, dtype=np.int64)
    for leg, t in zip(path, types):
        h = mom[leg] % P; a = pol[leg] % P
        qin = q.copy(); q = q + mom[leg]
        if t == "B":
            M0 = (np.outer(h, a) - np.outer(a, h)) % P; ML = None
        elif t == "J":
            Tn = np.einsum("ijklm,j,k->ilm", eps, h, a) % P            # N^{im} = T[i,l,m] kout_l
            M0 = np.einsum("ilm,l->im", Tn, q % P) % P
            ML = [Tn[:, l, :] % P for l in range(5)]
        else:                                                           # Bstar, stored transposed as in T1
            v = v_mu % P
            def R(k): return (int(k @ v) % P * E - np.outer(k, v)) % P
            M0 = R(qin % P).T % P
            ML = [R(E[l]).T % P for l in range(5)]
        new = np.einsum("abm,bc->acm", C, M0) % P
        if ML is not None:
            for l in range(5):
                new = (new + shift(np.einsum("abm,bc->acm", C, ML[l]) % P, l, S4)) % P
        C = new
    return C

def term_value():
    C2 = chain_poly(path2, types2)                 # polynomials in u
    C3 = chain_poly(path3, types3)                 # polynomials in w
    tot2 = sum(mom[l] for l in path2) % P; tot3 = sum(mom[l] for l in path3) % P
    # U1[j,J,k,:] = (tot2_j + u_j) C2[J,k,:]
    U1 = np.stack([(int(tot2[j]) * C2 + shift(C2, j, S4)) % P for j in range(5)])
    # W1[i,l,J,m,:] = w_i (tot3_l + w_l) C3[J,m,:]
    W0 = np.stack([(int(tot3[l]) * C3 + shift(C3, l, S4)) % P for l in range(5)])     # [l,J,m,:]
    W1 = np.stack([shift(W0, i, S4) for i in range(5)])                               # [i,l,J,m,:]
    N = np.zeros((len(M4), len(M4)), dtype=np.int64)
    for idx in np.argwhere(eps):
        i, j, k, l, m = idx; sg = int(eps[i, j, k, l, m])
        # A: eps^{ijklm} y3_i k2_j k3_l C2[J,k] C3[J,m]
        N = (N + sg * ((U1[j, :, k, :].T @ W1[i, l, :, m, :]) % P)) % P
        # B: - eps^{i a k b m} k2_a k3_b y3_J C2[J,k] C3[i,m]   (rename a=j, b=l)
        Bt = np.zeros((len(M4), len(M4)), dtype=np.int64)
        for J in range(5):
            Bt = (Bt + np.outer(U1[j, J, k, :], W1[J, l, i, m, :])) % P
        N = (N - sg * Bt) % P
    phi2 = mgf_coeffs(path2); phi3 = mgf_coeffs(path3)
    Nw = N[sum4[:, None], sum4[None, :]]
    Tm = (((phi2[IDX2] * phi3[IDX3]) % P) * BN) % P
    Tm = (((Tm * FW) % P) * Nw) % P
    Tagg = (OH.T @ Tm @ OH) % P
    val = int(np.sum((Tagg * XM) % P) % P)
    return (val * inv(factorial(5) ** 2)) % P

def main():
    t0 = time.time(); val = term_value(); t1 = time.time()
    reps = 3
    for _ in range(reps): term_value()
    t2 = time.time()
    print("moment method value modulo %d: %d" % (P, val))
    print("one-off setup (index tables, shared by all terms): %.2f s" % t_setup)
    print("per term: first call %.3f s, then %.3f s on average over %d repeats" % (t1 - t0, (t2 - t1) / reps, reps))
    ref = None
    try:
        for line in open("timing_one_term.out"):
            if line.startswith("value modulo"):
                ref = int(line.split(":")[1].split()[0])
    except OSError:
        pass
    print("brute-force reference:", ref, " agreement:", ref == val if ref is not None else "reference file not found")

if __name__ == "__main__":
    main()
