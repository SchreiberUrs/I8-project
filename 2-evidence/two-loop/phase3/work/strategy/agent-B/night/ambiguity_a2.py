#!/usr/bin/env python3
"""One-loop ambiguity space, block with two forms (a = 2), and the extension of the a = 0 classes.

Strategy agent B, I8 project, night task (FOLLOWUP-004, item 1).   python3 -B ambiguity_a2.py

Cochains of the block a = 2: functions of two closed two-forms F_i = k_i ^ a_i and four
divergence-free vector fields V_m = x_m, on Fourier modes with total momentum zero; SL(5)-
invariant, linear in each a_i and x_m, depending on (k_i, a_i) only through k_i ^ a_i,
symmetric in the forms, antisymmetric in the vectors, of total degree 12 in the momenta
(d = 11 + a/2).  By the first fundamental theorem they are spanned by monomials
    prod_m (x_m . c_m) * det(c..) * det(c..),
with the 14 covector slots filled by the ten free momenta and by (k_i, a_i), antisymmetrized.

Steps
  1. random monomials, graded-symmetrized, evaluated at random six-leg points modulo a prime,
     until the rank is stable: dim C_2.
  2. delta_V (brackets vector-vector and vector-form of E(5,10)) of a basis, at random
     seven-leg points (2 forms, 5 vectors): rank; dim ker delta_V.
  3. the three cocycles c_0 of the block a = 0 (ambiguity_a0.py), evaluated on
     ([F_0, F_1], V_0..V_4): is there c_2 with  delta_V c_2 = - c_0([F,F], ...)?  This is the
     first condition for a class of the vector-field algebra to extend to E(5,10).
"""
import sys, time
from itertools import combinations, permutations
import numpy as np
import ambiguity_a0 as A0

import os
P = int(os.environ.get("I8_PRIME", "2147483629"))      # second prime used for the re-runs: 2147483587
SUB5 = list(combinations(range(8), 5)); SUBIDX = {s: i for i, s in enumerate(SUB5)}
S4 = list(permutations(range(4)))
S4SIGN = [A0.perm_sign(p) for p in S4]

def det5(Mat, p=P):
    """det of batch (B,5,5) modulo p, by Laplace expansion along the first two rows (no inverses)"""
    B = Mat.shape[0]; tot = np.zeros(B, dtype=np.int64)
    for i, j in combinations(range(5), 2):
        rest = [c for c in range(5) if c not in (i, j)]
        m2 = (Mat[:, 0, i] * Mat[:, 1, j] - Mat[:, 0, j] * Mat[:, 1, i]) % p
        a, b, c = rest
        m3 = (Mat[:, 2, a] * ((Mat[:, 3, b] * Mat[:, 4, c] - Mat[:, 3, c] * Mat[:, 4, b]) % p)
              - Mat[:, 2, b] * ((Mat[:, 3, a] * Mat[:, 4, c] - Mat[:, 3, c] * Mat[:, 4, a]) % p)
              + Mat[:, 2, c] * ((Mat[:, 3, a] * Mat[:, 4, b] - Mat[:, 3, b] * Mat[:, 4, a]) % p)) % p
        sgn = (-1) ** (i + j + 1)
        tot = (tot + sgn * m2 % p * m3) % p
    return tot

def tables(kF, aF, kV, xV):
    """pairings (B,4,8) and the 56 determinants (B,56) of the covectors [kF0,kF1,kV0..3,aF0,aF1]"""
    cov = np.concatenate([kF, kV, aF], axis=1)                       # (B,8,5)
    pair = ((xV[:, :, None, :] * cov[:, None, :, :]) % P).sum(axis=3) % P
    dets = np.stack([det5(cov[:, list(s), :]) for s in SUB5], axis=1)
    return pair, dets

def det_lookup(dets, idx):
    """idx: 5 covector indices; signed determinant from the table, 0 if repeated"""
    if len(set(idx)) < 5: return None, 0
    order = sorted(range(5), key=lambda t: idx[t]); sgn = A0.perm_sign(order)
    return SUBIDX[tuple(sorted(idx))], sgn

def sym_terms(mono):
    """all 192 relabelled copies of a monomial as (sign, x-slots[4], det1 key, det2 key), zero ones dropped.
    mono = (xt[4], d1[5], d2[5]) with tokens 0..7 free covectors and 8,9 / 10,11 the pair (k,a) of form 0 / 1."""
    xt, d1, d2 = mono; out = []
    for fs in (0, 1):                                    # exchange of the two forms
        for vp, vs in zip(S4, S4SIGN):                   # permutation of the vectors
            for a0 in (0, 1):                            # antisymmetrization of (k_0, a_0)
                for a1 in (0, 1):
                    def res(t):
                        if t < 8:
                            if t < 2: return t ^ fs
                            if t < 6: return 2 + vp[t - 2]
                            return 6 + ((t - 6) ^ fs)
                        f = (t - 8) // 2; isA = (t - 8) % 2
                        fl = a0 if f == 0 else a1
                        isA ^= fl; f ^= fs
                        return (6 + f) if isA else f
                    sgn = vs * (-1) ** (a0 + a1)
                    xs = [0] * 4
                    for m in range(4): xs[vp[m]] = res(xt[m])
                    k1, s1 = det_lookup(None, [res(t) for t in d1])
                    k2, s2 = det_lookup(None, [res(t) for t in d2])
                    if s1 == 0 or s2 == 0: continue
                    out.append((sgn * s1 * s2, xs, k1, k2))
    return out

def eval_mono(terms, pair, dets):
    tot = np.zeros(pair.shape[0], dtype=np.int64)
    for sgn, xs, k1, k2 in terms:
        v = pair[:, 0, xs[0]] * pair[:, 1, xs[1]] % P * pair[:, 2, xs[2]] % P * pair[:, 3, xs[3]] % P
        v = v * dets[:, k1] % P * dets[:, k2] % P
        tot = (tot + sgn * v) % P
    return tot

def random_mono(rng):
    while True:
        pos = list(rng.permutation(14)[:4])             # positions of the special tokens 8..11
        slots = [None] * 14
        for t, q in zip((8, 9, 10, 11), pos): slots[q] = t
        for q in range(14):
            if slots[q] is None: slots[q] = int(rng.integers(0, 6))
        xt, d1, d2 = slots[:4], slots[4:9], slots[9:]
        if any(xt[m] == 2 + m for m in range(4)): continue           # x_m . k_m = 0
        base = lambda t: t if t < 8 else ((t - 8) // 2 if (t - 8) % 2 == 0 else 6 + (t - 8) // 2)
        if len({base(t) for t in d1}) < 5 or len({base(t) for t in d2}) < 5: continue
        return (xt, d1, d2)

def rand_cfg(rng, B, nF, nV):
    n = nF + nV
    k = rng.integers(1, P, size=(B, n, 5), dtype=np.int64); k[:, n - 1] = (-k[:, :n - 1].sum(axis=1)) % P
    a = rng.integers(1, P, size=(B, nF, 5), dtype=np.int64)
    x = rng.integers(1, P, size=(B, nV, 5), dtype=np.int64)
    kV = k[:, nF:]
    dot = (x[:, :, :4] * kV[:, :, :4] % P).sum(axis=2) % P
    inv = np.vectorize(lambda v: pow(int(v), P - 2, P))(kV[:, :, 4]).astype(np.int64)
    x[:, :, 4] = (-dot * inv) % P
    return k[:, :nF], a, kV, x

def rowreduce_rank(M):
    return A0.rank_mod(M, P)

def pivot_columns(M):
    """indices of a maximal independent set of columns modulo P"""
    M = M.copy() % P; rows, cols = M.shape; r = 0; piv = []
    for c in range(cols):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]; M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), P - 2, P) % P
        for t in np.nonzero(M[:, c])[0]:
            if t != r: M[t] = (M[t] - M[t, c] * M[r]) % P
        piv.append(c); r += 1
        if r == rows: break
    return piv

def nullspace(M):
    """basis of {v : M v = 0} modulo P, as columns"""
    M = M.copy() % P; rows, cols = M.shape; r = 0; piv = []
    for c in range(cols):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]; M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), P - 2, P) % P
        for t in np.nonzero(M[:, c])[0]:
            if t != r: M[t] = (M[t] - M[t, c] * M[r]) % P
        piv.append(c); r += 1
        if r == rows: break
    free = [c for c in range(cols) if c not in piv]; N = np.zeros((cols, len(free)), dtype=np.int64)
    for n, f in enumerate(free):
        N[f, n] = 1
        for rr, c in enumerate(piv): N[c, n] = (-M[rr, f]) % P
    return N

def main():
    t0 = time.time(); rng = np.random.default_rng(20261122)
    # ---- 1. the cochain space C_2
    B6 = 700
    kF, aF, kV, xV = rand_cfg(rng, B6, 2, 4); pair, dets = tables(kF, aF, kV, xV)
    cols = []; monos = []; rank = 0; stale = 0; hist = []
    while stale < 4:
        new = []
        for _ in range(150):
            m = random_mono(rng); terms = sym_terms(m)
            if not terms: continue
            v = eval_mono(terms, pair, dets)
            if v.any(): new.append(v); monos.append(terms)
        cols += new
        r = rowreduce_rank(np.stack(cols, axis=1))
        stale = stale + 1 if r == rank else 0
        rank = r; hist.append((len(cols), r))
        assert rank < B6 - 20, "increase the number of evaluation points"
    print("block a = 2: %d nonzero symmetrized monomials sampled; rank history %s" % (len(cols), hist[-6:]))
    V = np.stack(cols, axis=1); piv = pivot_columns(V); D2 = len(piv)
    print("dim C_2 = %d   (%.0f s)" % (D2, time.time() - t0), flush=True)
    basis = [monos[c] for c in piv]
    # ---- 2. delta_V on seven legs (F0, F1, V0..V4)
    B7 = D2 + 60
    kF, aF, kV, xV = rand_cfg(rng, B7, 2, 5)
    odd = [False, False] + [True] * 5
    Dm = np.zeros((B7, D2), dtype=np.int64)
    def add_terms(kF6, aF6, kV6, xV6, sign):
        pr, dt = tables(kF6, aF6, kV6, xV6)
        for c, terms in enumerate(basis):
            Dm[:, c] = (Dm[:, c] + sign * eval_mono(terms, pr, dt)) % P
    dotp = lambda u, v: (u * v % P).sum(axis=1) % P
    for i in range(7):
        for j in range(i + 1, 7):
            rest = [m for m in range(7) if m not in (i, j)]
            ks = A0.perm_sign([q for q in [i, j] + rest if odd[q]])
            if i >= 2:                                           # vector-vector: [X_i, X_j]
                vi, vj = i - 2, j - 2
                a_ = dotp(xV[:, vi], kV[:, vj]); b_ = dotp(xV[:, vj], kV[:, vi])
                xm = (a_[:, None] * xV[:, vj] - b_[:, None] * xV[:, vi]) % P; km = (kV[:, vi] + kV[:, vj]) % P
                others = [q - 2 for q in rest if q >= 2]
                add_terms(kF, aF, np.concatenate([km[:, None], kV[:, others]], axis=1),
                          np.concatenate([xm[:, None], xV[:, others]], axis=1), ks)
            elif j >= 2:                                         # form i, vector j: coefficient function -[F,V] = L_V F
                vj = j - 2
                a_ = dotp(xV[:, vj], kF[:, i]); b_ = dotp(xV[:, vj], aF[:, i])
                am = (a_[:, None] * aF[:, i] - b_[:, None] * kF[:, i]) % P; km = (kF[:, i] + kV[:, vj]) % P
                o = 1 - i; others = [q - 2 for q in rest if q >= 2]
                add_terms(np.stack([km, kF[:, o]], axis=1), np.stack([am, aF[:, o]], axis=1), kV[:, others], xV[:, others], ks)
    rD = rowreduce_rank(Dm)
    print("delta_V on C_2 at %d seven-leg points: rank %d; dim ker delta_V = %d   (%.0f s)" % (B7, rD, D2 - rD, time.time() - t0), flush=True)
    # ---- 3. extension of the three a = 0 classes
    reps = A0.orbits()
    rng0 = np.random.default_rng(7)
    k6, x6 = A0.random_legs(rng0, 3 * len(reps), 6, P); V0 = A0.evaluate(k6, x6, reps, P)
    piv0 = pivot_columns(V0)
    k7, x7 = A0.random_legs(rng0, 2 * len(reps), 7, P); D0 = A0.delta(k7, x7, reps, P)[:, piv0]
    N0 = nullspace(D0)                                            # 3 cocycles, in terms of the 9 independent candidates
    assert N0.shape == (len(piv0), 3) and len(piv0) == 9, N0.shape
    # Z = [F0, F1]: Z_m = det(e_m, k0, a0, k1, a1)
    E = np.eye(5, dtype=np.int64)
    Z = np.stack([det5(np.stack([np.broadcast_to(E[m], (B7, 5)), kF[:, 0], aF[:, 0], kF[:, 1], aF[:, 1]], axis=1)) for m in range(5)], axis=1)
    kz = (kF[:, 0] + kF[:, 1]) % P
    assert not (dotp(Z, kz)).any(), "[F,F] is not divergence-free"
    k6 = np.concatenate([kz[:, None], kV], axis=1); x6 = np.concatenate([Z[:, None], xV], axis=1)
    # exact integer matrix product, then reduction (an int64 product of residues would overflow)
    T = np.array((A0.evaluate(k6, x6, reps, P)[:, piv0].astype(object) @ N0.astype(object)) % P, dtype=np.int64)     # (B7, 3)
    print("c_0([F,F], V^5) nonzero for the three classes:", [bool(T[:, r].any()) for r in range(3)])
    rA = rowreduce_rank(np.concatenate([Dm, T], axis=1))
    print("rank [delta_V C_2 | c_0 terms] = %d, against %d: of the 3 classes of the block a = 0, %d combination(s) pass the first extension condition"
          % (rA, rD, 3 - (rA - rD)))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
