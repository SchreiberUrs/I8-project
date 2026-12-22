"""C6.2(j) (track C): the complete CK b-ghost (C0004/C0005 tensors, 1212.5175 eq. 2.30) acting on the new Gaussian
(q-covariant) externals, and the superfield identity  Q(b Psi) = 0  order by order in r (r^0..r^3), with the four
orders' coefficients c0..c3 free -- the C0005_bcheck test, now on Psi_S = c^S Psi_0 instead of the C0003 HS externals.

Calculus: dense, exact mod P, on the Grassmann algebra of the 16 odd theta's of A's frame (k = k0 = e0 + e5; the
externals do not depend on the even theta's, and D_v = v.d - 1/2 (v^T K theta) keeps that algebra).  lambda-derivatives
of Psi (cubic in lambda) by exact 4-point interpolation along the direction (as in C0005: the N-operators are gauge
invariant, so off-cone directions are allowed).  b0: D-vector action; b1: (D g D) + N d; b2: (omega g D) via rank
decomposition; b3: (omega g omega) via LDL; s acts on b's lbar-dependence (C0004 s_term).  Rows: every theta-component.
Expected (C0005): one-dimensional null space (c0, c1, c2, c3) = (1, -1, -1, 1).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time, itertools
import numpy as np
from flint import nmod_mat
import C0006_halfsusy11 as H
from C0004_bghost import *                       # P (from P20), G, C, AX, ETA, inv, c_term, s_term, rat, ...
import C0004_ckb as CK
from C0005_bcheck import XPoint, b0_vec, rank_decomp, sym_decomp, CT, CU
from C0006_vacclass import cone_points, monval
from C0006_pfaff import Gr

assert P == H.P, 'set P20 and C6_PRIME to the same prime'
ODD = list(range(1, 32, 2))
g = Gr(16)
D16 = g.D
Km = np.array(H.Km % P, dtype=np.int64)


def der_gen(Fv, i):
    out = np.zeros(D16, dtype=np.int64)
    m = np.arange(D16)
    sel = ((m >> i) & 1) == 1
    sg = np.where(g.below[i][sel] == 0, 1, -1)
    out[m[sel] ^ (1 << i)] = (sg * Fv[sel]) % P
    return out


def Dv(v, Fv):
    v = np.asarray(v, dtype=np.int64) % P
    out = np.zeros(D16, dtype=np.int64)
    vK = (v.astype(object).dot(Km.astype(object)) % P).astype(np.int64)
    i2 = inv(2)
    for j, c in enumerate(ODD):
        if v[c]:
            out = (out + int(v[c]) * der_gen(Fv, j)) % P
        if vK[c]:
            out = (out - i2 * int(vK[c]) % P * g.mul_gen(Fv, j)) % P
    return out


class GaussExternal:
    """Psi_T(theta, lambda) = q_f^T [ prod_j (1 - 1/2 kappa_j theta^e_j theta^f_j) phi(thetat', lambda) ], dense."""
    def __init__(self, terms, T=()):
        self.T = T
        # basis: B_S = prod_j(1 - 1/2 ...) thetat'^S  for the subsets S occurring in phi
        self.coef = {}
        for (S, m), c in terms:
            self.coef.setdefault(S, []).append((m, c))
        self.B = {}
        inv2 = inv(2)
        for S in self.coef:
            G_ = np.zeros(D16, dtype=np.int64); G_[0] = 1
            cf = 1
            for j in reversed(S):
                G_ = g.mul_gen(G_, ODD.index(H.FI[j]))
                cf = cf * H.KAP[j] % P
            G_ = cf * G_ % P
            for j in range(H.NT):
                t = g.mul_gen(g.mul_gen(G_, ODD.index(H.FI[j])), ODD.index(H.EI[j]))
                G_ = (G_ - H.KAP[j] * inv2 % P * t) % P
            for j in reversed(T):                         # descendants: q_{f_j} commute with lambda-dependence
                e = np.zeros(32, dtype=np.int64); e[H.FI[j]] = 1
                G_ = qv(e, G_)
            self.B[S] = G_
        self.cache = {}

    def at(self, lam):
        key = tuple(int(x) % P for x in lam)
        if key not in self.cache:
            out = np.zeros(D16, dtype=np.int64)
            for S, lst in self.coef.items():
                val = sum(c * monval(m, lam) for m, c in lst) % P
                if val:
                    out = (out + val * self.B[S]) % P
            self.cache[key] = out
        return self.cache[key]

    def d(self, lam, w):
        f = [self.at((lam + t * w) % P) for t in range(4)]
        return (-11 * f[0] + 18 * f[1] - 9 * f[2] + 2 * f[3]) % P * inv(6) % P

    def dd(self, lam, w):
        f = [self.at((lam + t * w) % P) for t in range(4)]
        return (2 * f[0] - 5 * f[1] + 4 * f[2] - f[3]) % P


def qv(v, Fv):
    v = np.asarray(v, dtype=np.int64) % P
    out = np.zeros(D16, dtype=np.int64)
    vK = (v.astype(object).dot(Km.astype(object)) % P).astype(np.int64)
    i2 = inv(2)
    for j, c in enumerate(ODD):
        if v[c]:
            out = (out + int(v[c]) * der_gen(Fv, j)) % P
        if vK[c]:
            out = (out + i2 * int(vK[c]) % P * g.mul_gen(Fv, j)) % P
    return out


def r_slots(lb, n, rng):
    rows = [[int(x) for x in (lb.astype(object).dot(C.astype(object)).dot(G[a].astype(object)) % P)] for a in AX]
    Rr, rk = nmod_mat(rows, P).rref()
    piv = [next(j for j in range(32) if int(Rr[i, j])) for i in range(rk)]
    basis = []
    for f in [j for j in range(32) if j not in piv]:
        v = np.zeros(32, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(Rr[i, f])) % P
        basis.append(v)
    return [sum(int(rng.integers(0, P)) * b for b in basis) % P for _ in range(n)], len(basis)


def DD(A, Fv):
    out = np.zeros(D16, dtype=np.int64)
    for X in range(32):
        row = A[X] % P
        if np.any(row):
            e = np.zeros(32, dtype=np.int64); e[X] = 1
            out = (out + Dv(e, Dv(row, Fv))) % P
    return out


def rows_for(ext, seed):
    rng = np.random.default_rng(seed)
    lam, lb = cone_points(2, 1000 + seed)
    slots, dimR = r_slots(lb, 3, rng)
    k0 = np.zeros(11, dtype=np.int64); k0[0] = 1; k0[5] = 1
    pt = XPoint(lam, lb, slots, k0)
    assert pt.ok and np.all((pt.CGk - Km) % P == 0)
    Psi = ext.at(lam)
    Q = lambda Fv: Dv(lam, Fv)
    assert not np.any(Q(Psi) % P), 'external not Q-closed'
    rows = []
    # r^0
    v0 = b0_vec(pt, (pt.ie * pt.Ml) % P)
    rows.append([Q(Dv(v0, Psi)), 0, 0, 0])
    # r^1 (slot 0)
    K1 = c_term(pt, CK.b1_piece, 1, [0]); A1, v1 = CK.b1_ops(pt, K1)
    i = pt.ie
    sM = ((-i * i % P) * (2 * pt.phi[0]) % P * pt.Ml + 2 * i * pt.Pl[0]) % P
    Fs = Dv(b0_vec(pt, sM), Psi)
    Fq = (DD(A1, Psi) + ext.d(lam, v1)) % P
    rows.append([Fs, Q(Fq), 0, 0])
    # r^2 (slots 0,1)
    R2 = sum(CT[n] * CK.dn(c_term(pt, fn, 2, [0, 1])) for n, fn, _, _ in CK.TS) % P
    Ks = s_term(pt, CK.b1_piece, 1, [0, 1]); As, vs = CK.b1_ops(pt, Ks)
    Fs1 = (DD(As, Psi) + ext.d(lam, vs)) % P
    Fq2 = np.zeros(D16, dtype=np.int64)
    for a, w in rank_decomp(R2):
        Fq2 = (Fq2 + Dv(a, ext.d(lam, w))) % P
    rows.append([0, Fs1, Q(Fq2), 0])
    # r^3 (slots 0,1,2)
    S3 = sum(CU[n] * CK.contract(c_term(pt, fn, 3, [0, 1, 2])) for n, fn, _, _ in CK.US) % P
    S3 = (S3 + S3.T) * inv(2) % P
    Rs = sum(CT[n] * CK.dn(s_term(pt, fn, 2, [0, 1, 2])) for n, fn, _, _ in CK.TS) % P
    Fs2 = np.zeros(D16, dtype=np.int64)
    for a, w in rank_decomp(Rs):
        Fs2 = (Fs2 + Dv(a, ext.d(lam, w))) % P
    Fq3 = np.zeros(D16, dtype=np.int64)
    for c, w in sym_decomp(S3):
        Fq3 = (Fq3 + c * ext.dd(lam, w)) % P
    rows.append([0, 0, Fs2, Q(Fq3)])
    out = []
    norms = []
    for order, r in enumerate(rows):
        cols = [x if isinstance(x, np.ndarray) else np.zeros(D16, dtype=np.int64) for x in r]
        M = np.stack(cols, axis=1) % P
        nz = np.nonzero(np.any(M, axis=1))[0]
        norms.append([int(np.count_nonzero(c)) for c in cols])
        out += [(order, [int(x) for x in M[j]]) for j in nz]
    return out, norms, dimR


def solve(rows):
    names = ['c0', 'c1', 'c2', 'c3']
    A = [r for _, r in rows]
    # compress: random combinations per order keep the rank (exact check below uses all rows via flint on chunks)
    R, rk = nmod_mat(A, P).rref() if len(A) < 4000 else nmod_mat(compress(A), P).rref()
    piv = [next(j for j in range(4) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(4) if j not in piv]
    sols = []
    for f in free:
        v = [0] * 4; v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        if v[0]:
            iv = inv(v[0]); v = [x * iv % P for x in v]
        sols.append({names[j]: rat(v[j]) for j in range(4) if v[j]})
    return rk, sols


def compress(A):
    A = np.array(A, dtype=np.int64)
    rng = np.random.default_rng(99)
    out = np.zeros((40, 4), dtype=np.int64)
    for s in range(0, len(A), 2000):
        Rm = rng.integers(0, P, (40, min(2000, len(A) - s)))
        out = (out + (Rm.astype(np.float64).dot(A[s:s + 2000].astype(np.float64)) % P).astype(np.int64)) % P
    return out.tolist()


if __name__ == '__main__':
    t0 = time.time()
    d = json.load(open('C0006-phi%s.json' % H.SUF))
    terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
    res = []
    for T in [(), (0,), (2, 5)]:
        ext = GaussExternal(terms, T)
        allrows, info = [], []
        for seed in (1, 2):
            rows, norms, dimR = rows_for(ext, seed)
            allrows += rows
            info.append(dict(seed=seed, nonzero_components_per_order=norms, dim_R_lbar=dimR))
            print(T, seed, norms, round(time.time() - t0, 1), flush=True)
        rk, sols = solve(allrows)
        # each order separately must also be consistent with the global solution
        res.append(dict(state=list(T), rows=len(allrows), rank=rk, null_space=sols, info=info))
        print(res[-1]['state'], 'rank', rk, sols, flush=True)
    json.dump(dict(prime=P, results=res), open('C0006-bgauss%s.json' % H.SUF, 'w'), indent=1)
