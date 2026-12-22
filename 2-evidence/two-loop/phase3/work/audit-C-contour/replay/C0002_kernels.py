"""C2.2 start (track C): exact coefficient tensors of the 11D CK kernels on A's Cartan normal line.

Kernels (Karlsson arXiv:1412.5983 v3, eq. 4.4a-c; overall signs of b2, b3 and all normalisations are
irrelevant for the checks made here):
  b0  = 1/2 eta^-1 (lb g_ab lb)(l g^ab g^i D) d_i
  b1a = eta^-2 L1_{ab,cd} (l g^a D)(l g^bcd D)
  b1b = eta^-2 L1_{ab,cd} 2 (l g^abc_ij l) N^di d^j
  b2a = eta^-3 L2_{ab,cd,ef} (l g^abcij l)(l g^def D) N_ij
  R0  = eta^-1 (lb g^ab lb) d_b,   R1 = eta^-2 L1^{ab,cd} (l g_bcd D),
  R2  = 2 eta^-3 L2^{ab,cd,ef} (l g_bcdei l) eta_fj N^ij   (first part of the bracket)
  T   = 8 eta^-3 (lb g^ab lb)(lb r)(r r) N_ab
eta = (l g^ab l)(lb g_ab lb), L^(p) = antisymmetrisation over the p+1 index pairs of
(lb g lb)(lb g r)...(lb g r), r in the 23-dim subspace lb g^a r = 0 (Grassmann: coefficients of r-monomials
are antisymmetrised), N^ij = l g^ij w (coefficient vector g^ij l), D_alpha and d_i free.
A's frame: upper-index gammas G[a] (A0017_physical_cut), charge form C, normal line l(t) = e_0 + t e_7
(Cartan point at t = 0), and a rational non-Cartan pure lb = e_31 + e_24.
Computed exactly over Z:
  (1) eta(t) and its order at t = 0;
  (2) for each term, the numerator tensor as a polynomial in t (order of vanishing at t = 0), hence the
      holomorphic Cartan-normal pole order of the term;
  (3) exact scaling of each full term under (l, lb, r) -> (2l, 3lb, 5r): exponents of 2, 3, 5 equal the
      lambda, lambdabar and r counts used in C0002_degrees.py (so S''-weight = ghost number term by term).
"""
import os as _os, sys as _sys
_A = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'two-loop-A', 'work')
if _os.path.isdir(_A):
    _sys.path.insert(0, _os.path.abspath(_A))   # A's fixture modules, read-only

import json
from fractions import Fraction
from itertools import combinations, permutations
import numpy as np
import A0017_physical_cut as pc

G = [g.astype(np.int64) for g in pc.G]
S = pc.S
C = pc.charge_form().astype(np.int64)
I32 = np.eye(32, dtype=np.int64)
DT = np.int64
AX = range(11)


def psign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1:])


_BL = {}


def blade(idx):
    """Antisymmetrised product of upper gammas (unit weight); zero on repeated indices."""
    idx = tuple(idx)
    if len(set(idx)) < len(idx):
        return None
    key = tuple(sorted(idx))
    if key not in _BL:
        m = I32.copy()
        for a in key:
            m = m.dot(G[a])
        _BL[key] = m
    return psign([key.index(x) for x in idx]) * _BL[key]


def unit(i):
    v = np.zeros(32, dtype=DT); v[i] = 1
    return v


NORMAL = None


def lam(t):
    return unit(0) + t * (unit(7) if NORMAL is None else NORMAL)


LBAR = unit(31) + unit(24)


def two_form(u, v):
    """(u g^ab v) as 11x11 antisymmetric matrix (upper indices)."""
    M = np.zeros((11, 11), dtype=DT)
    for a, b in combinations(AX, 2):
        x = u.dot(C).dot(blade((a, b))).dot(v)
        M[a, b], M[b, a] = x, -x
    return M


def lower2(M):
    return np.array([[S[a] * S[b] * M[a, b] for b in AX] for a in AX], dtype=DT)


def eta(l, lb):
    return int(np.sum(two_form(l, l) * lower2(two_form(lb, lb))))


def r_basis(lb):
    """Basis of {r : lb C g^a r = 0} (exact)."""
    from A0016_geometry import kernel
    rows = [[int(x) for x in lb.dot(C).dot(G[a])] for a in AX]
    ker = kernel(rows, 32)
    out = []
    for v in ker:
        den = 1
        for x in v:
            den = den * Fraction(x).denominator // np.gcd(den, Fraction(x).denominator)
        out.append(np.array([int(Fraction(x) * den) for x in v], dtype=DT))
    return out


def pair_vectors(lb, rs):
    M = lower2(two_form(lb, lb))
    P = [lower2(two_form(lb, r)) for r in rs]                          # (lb g_ab r)
    return M, P


def L1(M, P):
    """L1_{ab,cd}(r) for each r: (M_ab P_cd - M_cd P_ab) (unit normalisation)."""
    return [np.einsum('ab,cd->abcd', M, p) - np.einsum('ab,cd->abcd', p, M) for p in P]


def L2(M, P1, P2):
    """Coefficient of r1 r2 in L2 (antisymmetrised over the three pairs and over r1 <-> r2)."""
    slots = (M, P1, P2)
    out = np.zeros((11,) * 6, dtype=DT)
    for perm in permutations(range(3)):
        s = psign(perm)
        A, B, Cc = (slots[perm[0]], slots[perm[1]], slots[perm[2]])
        out = out + s * np.einsum('ab,cd,ef->abcdef', A, B, Cc)
    return out


def lam_rows(l, k):
    """(l C g^{a1..ak}) as an array of shape (11,)*k + (32,)."""
    out = np.zeros((11,) * k + (32,), dtype=DT)
    for idx in np.ndindex(*(11,) * k):
        bl = blade(idx)
        if bl is not None:
            out[idx] = l.dot(C).dot(bl)
    return out


def lam_bil(l, k):
    """(l g^{a1..ak} l) as an array of shape (11,)*k."""
    out = np.zeros((11,) * k, dtype=DT)
    for idx in combinations(AX, k):
        x = l.dot(C).dot(blade(idx)).dot(l)
        for p in permutations(range(k)):
            out[tuple(idx[i] for i in p)] = psign(p) * x
    return out


def lower_index(T, axis):
    sh = [1] * T.ndim
    sh[axis] = 11
    return T * np.array(S, dtype=DT).reshape(sh)


def numerators(t, lb, rs, which):
    l = lam(t)
    M, P = pair_vectors(lb, rs)
    res = {}
    if 'b0' in which:
        A3 = np.zeros((11, 11, 11, 32), dtype=DT)   # (l C g^a g^b g^i), a != b
        for a in AX:
            for b in AX:
                if a != b:
                    for i in AX:
                        A3[a, b, i] = l.dot(C).dot(G[a]).dot(G[b]).dot(G[i])
        res['b0'] = np.einsum('ab,abix->ix', M, A3)
    if 'R0' in which:
        res['R0'] = two_form(lb, lb)
    if 'b1a' in which or 'R1' in which or 'b1b' in which:
        L1s = L1(M, P)
    if 'b1a' in which:
        A1 = lam_rows(l, 1)
        A3r = lam_rows(l, 3)
        out = []
        for L in L1s:
            n = np.einsum('abcd,ax,bcdy->xy', L, A1, A3r, optimize=True)
            out.append(n - n.T)
        res['b1a'] = np.array(out, dtype=DT)
    if 'R1' in which:
        A3r = lam_rows(l, 3)
        # L1^{ab,cd} (l g_bcd D): lower b,c,d on the gamma side == use lowered L with upper gammas;
        # free index a is raised: multiply by S[a]
        res['R1'] = np.array([lower_index(np.einsum('abcd,bcdx->ax', L, A3r), 0) for L in L1s], dtype=DT)
    if 'b1b' in which:
        V5 = lower_index(lower_index(lam_bil(l, 5), 3), 4)          # (l g^abc_ij l)
        Ndi = np.zeros((11, 11, 32), dtype=DT)                  # coefficient of w in N^di
        for d in AX:
            for i in AX:
                bl = blade((d, i))
                if bl is not None:
                    Ndi[d, i] = bl.dot(l)
        res['b1b'] = np.array([np.einsum('abcd,abcij,dix->jx', L, V5, Ndi, optimize=True) for L in L1s], dtype=DT)
    if 'T' in which:
        Nab = np.zeros((11, 11, 32), dtype=DT)
        for a in AX:
            for b in AX:
                bl = blade((a, b))
                if bl is not None:
                    Nab[a, b] = S[a] * S[b] * bl.dot(l)              # N_ab coefficient (lower)
        res['T'] = np.einsum('ab,abx->x', two_form(lb, lb), Nab)    # times (lb r)(r r): t-independent
    if 'b2a' in which or 'R2' in which:
        V5 = lam_bil(l, 5)
        rng = np.random.default_rng(11)
        probes = [(sum(int(c) * r for c, r in zip(rng.integers(-2, 3, len(rs)), rs)),
                   sum(int(c) * r for c, r in zip(rng.integers(-2, 3, len(rs)), rs))) for _ in range(2)]
        Nij = np.zeros((11, 11, 32), dtype=DT)
        for i in AX:
            for j in AX:
                bl = blade((i, j))
                if bl is not None:
                    Nij[i, j] = S[i] * S[j] * bl.dot(l)
        if 'b2a' in which:
            A3r = lam_rows(l, 3)
            out = []
            for (r1, r2) in probes:
                L = L2(M, lower2(two_form(lb, r1)), lower2(two_form(lb, r2)))
                X = np.tensordot(L, V5, axes=([0, 1, 2], [0, 1, 2]))
                Y = np.einsum('defij,defy->ijy', X, A3r)
                out.append(np.einsum('ijy,ijx->xy', Y, Nij))
            res['b2a'] = np.array(out, dtype=DT)
        if 'R2' in which:
            Nup = np.zeros((11, 11, 32), dtype=DT)
            for i in AX:
                for j in AX:
                    bl = blade((i, j))
                    if bl is not None:
                        Nup[i, j] = bl.dot(l)
            Sv = np.array(S, dtype=DT)
            out = []
            for (r1, r2) in probes:
                L = L2(M, lower2(two_form(lb, r1)), lower2(two_form(lb, r2)))
                # L^{ab,cd,ef}(l g_bcdei l) eta_fj N^ij = S_a sum_{f,i} S_i X[a,f,i] N^{if},  X = L_low . V5_up
                X = np.tensordot(L, V5, axes=([1, 2, 3, 4], [0, 1, 2, 3]))      # axes a, f, i
                Z = np.einsum('afi,i,ifx->ax', X, Sv, Nup, optimize=True)
                out.append(Z * Sv.reshape(11, 1))
            res['R2'] = np.array(out, dtype=DT)

    if 'b1c' in which or 'b2b' in which or 'b3' in which:
        V5 = lam_bil(l, 5)
        Sv = np.array(S, dtype=DT)
        Nlow = np.zeros((11, 11, 32), dtype=DT)
        for i in AX:
            for j in AX:
                bl = blade((i, j))
                if bl is not None:
                    Nlow[i, j] = S[i] * S[j] * bl.dot(l)
        rng = np.random.default_rng(11)
        probes = [(sum(int(c) * r for c, r in zip(rng.integers(-2, 3, len(rs)), rs)),
                   sum(int(c) * r for c, r in zip(rng.integers(-2, 3, len(rs)), rs))) for _ in range(2)]
    if 'b1c' in which:
        L1s = L1(M, P)
        out = []
        for L in L1s:
            # (eta^b_p eta^d_q - eta^bd eta_pq)(l g^apcij l) N_ij d^q, with L1_{ab,cd} lowered
            A_ = np.einsum('abcd,abcij,ijx->dx', L, V5, Nlow, optimize=True)            # p=b, q=d
            Lt = np.einsum('abcb,b->ac', L, Sv)                                          # eta^{bd} L_{ab,cd}
            B_ = np.einsum('ac,aqcij,ijx->qx', Lt, V5, Nlow, optimize=True) * Sv.reshape(11, 1)
            out.append(A_ - B_)
        res['b1c'] = np.array(out, dtype=DT)
    if 'b2b' in which:
        A1 = lam_rows(l, 1)
        out = []
        for (r1, r2) in probes:
            L = L2(M, lower2(two_form(lb, r1)), lower2(two_form(lb, r2)))
            # [(l g^abcei l) eta^fj - 2/3 eta^{f[a}(l g^{bce]ij} l)] (l g^d D) N_ij   (overall -1/3 * -12 dropped)
            T1 = np.einsum('abcdef,abcei,f,dy,ifx->xy', L, V5, Sv, A1, Nlow, optimize=True)
            # antisymmetrised second term, 4 placements of eta^{f.}: weights (+,-,+,-)/4
            t2 = np.einsum('fbcdef,f,bceij,dy,ijx->xy', L, Sv, V5, A1, Nlow, optimize=True)
            t2 -= np.einsum('afcdef,f,aceij,dy,ijx->xy', L, Sv, V5, A1, Nlow, optimize=True)
            t2 += np.einsum('abfdef,f,abeij,dy,ijx->xy', L, Sv, V5, A1, Nlow, optimize=True)
            t2 -= np.einsum('abcdff,f,abcij,dy,ijx->xy', L, Sv, V5, A1, Nlow, optimize=True)
            out.append(6 * T1 - t2)          # common factor 6 = 4 * 3/2 clears 2/3 * 1/4
        res['b2b'] = np.array(out, dtype=DT)
    if 'b3' in which:
        rng3 = np.random.default_rng(13)
        r3 = [sum(int(c) * r for c, r in zip(rng3.integers(-2, 3, len(rs)), rs)) for _ in range(3)]
        Qs = [M] + [lower2(two_form(lb, r)) for r in r3]
        W5 = V5
        out = np.zeros((32, 32), dtype=DT)
        Y1c = {}
        for perm in permutations(range(4)):
            sgn = psign(perm)
            Q0, Q1, Q2, Q3 = (Qs[perm[0]], Qs[perm[1]], Qs[perm[2]], Qs[perm[3]])
            X1 = np.tensordot(Q0, W5, axes=([0, 1], [0, 1]))                 # c,i,j
            X2 = np.tensordot(X1, Q1, axes=([0], [0]))                       # i,j,d
            X2 = np.transpose(X2, (2, 0, 1))                                 # d,i,j
            # bracket term 1: S_l sum_g (sum_ef Q2_ef W[d,e,f,g,k]) Q3[g,l]
            key = (perm[2],)
            if key not in Y1c:
                Y1c[key] = np.tensordot(Q2, W5, axes=([0, 1], [1, 2]))       # d,g,k
            Yd = Y1c[key]
            Z1 = np.einsum('dgk,gl,l->dkl', Yd, Q3, Sv, optimize=True)
            # bracket term 2 (antisymmetrised eta^{h[d} W^{efg]kl}), placements (i),(ii),(iii); (iv) = 0
            Ef = np.tensordot(Q2, W5, axes=([0, 1], [0, 1]))                 # g,k,l   (sum_ef Q2_ef W[e,f,g,k,l])
            Z2 = np.einsum('gkl,gd,d->dkl', Ef, Q3, Sv, optimize=True)        # (i)
            R1m = np.einsum('h,hf,gh->fg', Sv, Q2, Q3, optimize=True)
            Z2 -= np.einsum('dfgkl,fg->dkl', W5, R1m, optimize=True)          # (ii)
            R2m = np.einsum('h,eh,gh->eg', Sv, Q2, Q3, optimize=True)
            Z2 += np.einsum('degkl,eg->dkl', W5, R2m, optimize=True)          # (iii)
            Z = 6 * Z1 - Z2                                                   # 6 clears 2/3 * 1/4
            Tt = np.tensordot(X2, Z, axes=([0], [0]))                         # i,j,k,l
            Y = np.tensordot(Tt, Nlow, axes=([0, 1], [0, 1]))                 # k,l,x
            Y = np.tensordot(Y, Nlow, axes=([0, 1], [0, 1]))                  # x,y
            out += sgn * (Y + Y.T)
        res['b3'] = out
    return res


ETA_POWER = {'b0': 1, 'R0': 1, 'b1a': 2, 'R1': 2, 'b1b': 2, 'b1c': 2, 'T': 3, 'b2a': 3, 'b2b': 3, 'R2': 3, 'b3': 4}
LAM_DEG = {'b0': 1, 'R0': 0, 'b1a': 2, 'R1': 1, 'b1b': 3, 'b1c': 3, 'T': 1, 'b2a': 4, 'b2b': 4, 'R2': 3, 'b3': 6}


def order_at_zero(samples):
    """samples[t] for t = 0..d of a tensor polynomial of degree <= d: Newton differences -> coefficients."""
    ts = sorted(samples)
    d = len(ts) - 1
    vals = [samples[t] for t in ts]
    coeffs = []
    # exact polynomial coefficients via Vandermonde inverse on integer nodes 0..d
    V = [[Fraction(t) ** k for k in range(d + 1)] for t in ts]
    # invert V
    n = d + 1
    Aug = [V[i] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if Aug[r][c] != 0)
        Aug[c], Aug[p] = Aug[p], Aug[c]
        pv = Aug[c][c]
        Aug[c] = [x / pv for x in Aug[c]]
        for r in range(n):
            if r != c and Aug[r][c] != 0:
                f = Aug[r][c]
                Aug[r] = [x - f * y for x, y in zip(Aug[r], Aug[c])]
    Vinv = [row[n:] for row in Aug]
    for k in range(n):
        ck = sum((Vinv[k][i] * vals[i] for i in range(n)), np.zeros_like(vals[0]) * 0)
        coeffs.append(ck)
    nz = [k for k, c in enumerate(coeffs) if any(x != 0 for x in np.asarray(c).reshape(-1))]
    return (nz[0] if nz else None), coeffs


def scaling_check(term, lb, rs):
    """Full term (numerator * eta^-p) at (l(1), lb, r) vs (2 l(1), 3 lb, 5 r): returns the exponents."""
    l1 = lam(1)
    base = numerators(1, lb, rs, [term])[term]
    e0 = eta(l1, lb)

    def scaled(a, b, c):
        global lam
        old = lam
        lam = lambda t: a * old(t)
        try:
            val = numerators(1, b * lb, [c * r for r in rs], [term])[term]
        finally:
            lam = old
        return val, eta(a * l1, b * lb)
    out = {}
    for name, (a, b, c) in {'lambda': (2, 1, 1), 'lambdabar': (1, 3, 1), 'r': (1, 1, 5)}.items():
        val, e1 = scaled(a, b, c)
        flatb = np.asarray(base).reshape(-1)
        flatv = np.asarray(val).reshape(-1)
        idx = next(i for i, x in enumerate(flatb) if x != 0)
        ratio = Fraction(int(flatv[idx]), int(flatb[idx])) * Fraction(e0, e1) ** ETA_POWER[term]
        assert all(Fraction(int(v)) == ratio * Fraction(int(w)) * Fraction(e1, e0) ** ETA_POWER[term]
                   for v, w in zip(flatv, flatb)), (term, name)
        base_num = {'lambda': 2, 'lambdabar': 3, 'r': 5}[name]
        k = 0
        x = ratio
        if x == 0:
            out[name] = None
            continue
        sgn = 1
        while x.denominator % base_num == 0 or x.numerator % base_num == 0:
            if x.numerator % base_num == 0:
                x /= base_num; k += 1
            else:
                x *= base_num; k -= 1
        assert x == 1, (term, name, ratio)
        out[name] = k
    return out


def main(terms=('b0', 'R0', 'b1a', 'R1', 'b1b', 'b1c', 'T', 'b2a', 'b2b', 'R2', 'b3'), lb=None, normal=None):
    global NORMAL
    if normal is not None:
        NORMAL = normal
    lb = LBAR if lb is None else lb
    assert all(lam(t).dot(C).dot(G[a]).dot(lam(t)) == 0 for a in AX for t in (1, 2))
    assert all(lb.dot(C).dot(G[a]).dot(lb) == 0 for a in AX)
    rs = r_basis(lb)
    etas = {t: eta(lam(t), lb) for t in range(4)}
    eta_order, eta_coeffs = order_at_zero({t: np.array([etas[t]], dtype=object) for t in range(3)})
    out = dict(lambdabar=[int(x) for x in lb], normal_line_vector=[int(x) for x in lam(1) - lam(0)], r_subspace_dimension=len(rs),
               eta_values={str(t): etas[t] for t in etas}, eta_order_at_t0=eta_order,
               eta_coefficients=[str(c[0]) for c in eta_coeffs], terms={})
    for term in terms:
        d = LAM_DEG[term]
        samples = {t: numerators(t, lb, rs, [term])[term] for t in range(d + 1)}
        ordn, coeffs = order_at_zero(samples)
        # verify the polynomial at an extra point
        chk = numerators(d + 1, lb, rs, [term])[term]
        rec = sum((coeffs[k] * (d + 1) ** k for k in range(d + 1)), np.zeros_like(coeffs[0]) * 0)
        assert all(Fraction(x) == Fraction(y) for x, y in zip(np.asarray(chk).reshape(-1), np.asarray(rec).reshape(-1)))
        nnz0 = int(sum(1 for x in np.asarray(coeffs[ordn]).reshape(-1) if x != 0)) if ordn is not None else 0
        out['terms'][term] = dict(eta_power=ETA_POWER[term], numerator_lambda_degree=d,
                                  numerator_order_at_t0=ordn, nonzero_leading_entries=nnz0,
                                  holomorphic_Cartan_pole_order=(ETA_POWER[term] * eta_order - ordn)
                                  if ordn is not None else None,
                                  scaling_exponents=scaling_check(term, lb, rs))
    return out


def N_preserves_cartan_ideal(lb):
    """N_ij (Lorentz generator on lambda) applied to eta and to B = (l g_ab l) vanishes at the Cartan point."""
    from itertools import combinations as comb
    def neta(t, i, j):
        l = lam(t); v = blade((i, j)).dot(l)
        M = lower2(two_form(lb, lb)); W = np.zeros((11, 11), dtype=DT)
        for a, b in comb(AX, 2):
            x = v.dot(C).dot(blade((a, b))).dot(l); W[a, b], W[b, a] = x, -x
        return int(2 * np.sum(W * M))
    def nb(t, i, j):
        l = lam(t); v = blade((i, j)).dot(l)
        return [int(v.dot(C).dot(blade((a, b))).dot(l)) for a, b in comb(AX, 2)]
    pr = list(comb(AX, 2))
    return dict(N_eta_at_t0_max=max(abs(neta(0, i, j)) for i, j in pr),
                N_eta_at_t1_max=max(abs(neta(1, i, j)) for i, j in pr),
                N_B_at_t0_max=max(abs(x) for i, j in pr for x in nb(0, i, j)),
                N_B_at_t1_max=max(abs(x) for i, j in pr for x in nb(1, i, j)))


def corner_table(poles):
    """Per one-loop corner (one propagator b_k and one cubic vertex B R R): maximal holomorphic pole and r count."""
    bR = {'b0': (poles['b0'], 0), 'b1a': (poles['b1a'], 1), 'b1b': (poles['b1b'], 1), 'b1c': (poles['b1c'], 1),
          'b2a': (poles['b2a'], 2), 'b2b': (poles['b2b'], 2), 'b3': (poles['b3'], 3)}
    RR = {'R0': (poles['R0'], 0), 'R1': (poles['R1'], 1), 'R2': (poles['R2'], 2)}
    best = {}
    for bk, (pb, rb) in bR.items():
        for r1, (p1, q1) in RR.items():
            for r2, (p2, q2) in RR.items():
                P = pb + p1 + p2 - 1                  # B = (l g l) has a simple zero
                rr = rb + q1 + q2
                if P not in best or rr < best[P][1]:
                    best[P] = ((bk, r1, r2), rr)
    Pmax = max(best)
    return dict(max_corner_pole=Pmax, min_r_at_max=best[Pmax][1], example=best[Pmax][0],
                pentagon_max_pole=5 * Pmax, pentagon_r_at_max=5 * best[Pmax][1],
                taylor_degrees_needed=5 * Pmax - 5 + 1,
                A17_bound_pole=45, A17_taylor_degrees=41)


def witt(i):
    from A0016_geometry import gamma as wgamma
    return np.array([wgamma(i, [int(k == j) for k in range(32)]) for j in range(32)], dtype=DT).T


def unipotent(pairs):
    U = I32.copy()
    for (kind, i, j, c) in pairs:
        off = 0 if kind == 'cre' else 5
        U = (I32 + c * witt(i + off).dot(witt(j + off))).dot(U)
    return U


U_LB = unipotent([('cre', 0, 3, 1), ('ann', 1, 4, -1), ('cre', 2, 4, 2), ('ann', 0, 2, 1), ('cre', 1, 3, -1)])
U_N = unipotent([('ann', 0, 3, 1), ('ann', 1, 4, 2), ('ann', 2, 3, -1)])     # fixes e_0
VARIANTS = [dict(lb=unit(31) + unit(24), normal=unit(7)),
            dict(lb=unit(31) + unit(3), normal=unit(28)),
            dict(lb=U_LB.dot(unit(31) + unit(24)), normal=unit(7)),
            dict(lb=U_LB.dot(unit(31) + unit(24)), normal=U_N.dot(unit(7)))]


if __name__ == '__main__':
    res = []
    for v in VARIANTS:
        lbv = v['lb']
        if not all(lbv.dot(C).dot(G[a]).dot(lbv) == 0 for a in AX):
            continue
        r = main(lb=lbv, normal=v['normal'])
        if r['eta_order_at_t0'] != 1:
            r['note'] = 'eta not of order one on this line; skipped in summary'
        res.append(r)
    summary = {}
    for r in res:
        if r['eta_order_at_t0'] == 1:
            for k, v in r['terms'].items():
                summary.setdefault(k, set()).add(v['holomorphic_Cartan_pole_order'])
    poles = {k: max(v) for k, v in summary.items()}
    NORMAL = None
    print(json.dumps(dict(variants=res, pole_orders_over_variants={k: sorted(v) for k, v in summary.items()},
                          N_preserves_cartan_ideal=N_preserves_cartan_ideal(LBAR),
                          one_loop_corner_budget=corner_table(poles)),
                     indent=1, default=str))
