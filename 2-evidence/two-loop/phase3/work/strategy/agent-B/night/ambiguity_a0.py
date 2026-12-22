#!/usr/bin/env python3
"""One-loop ambiguity space of the twisted model, block with no forms (a = 0).

Strategy agent B, I8 project, night task (FOLLOWUP-004, item 1).   python3 -B ambiguity_a0.py

Complex: scalar cochains c(s_1..s_6) of the Lie algebra of divergence-free vector
fields on C^5, on Fourier modes s_i = x_i exp(k_i.z) with x_i.k_i = 0 and total
momentum zero (local functionals modulo total derivatives); polynomial, SL(5)-
invariant, multilinear in the x_i, antisymmetric under exchange of legs, of total
degree 11 in the momenta.  This is the block a = 0, d = 11 of the six-leg sector
in which a one-loop ambiguity has to live (night/PROGRESS-001.md).

By the first fundamental theorem for SL(5) such a cochain is a combination of
  type A:  det(k_1..k_5) * sum over S_6 of prod_i (x_i . k_{j(i)}),  j a map without fixed points;
  type B:  det(k_1..k_5)^2 * antisymmetrization of det(x_1..x_5) (x_6 . k_1).
The script
  1. lists the type-A maps up to relabelling and evaluates all candidates at random points
     modulo a prime: dimension of the cochain space;
  2. evaluates the differential (delta c)(s_0..s_6) = sum_{i<j} (-1)^{i+j} c([s_i,s_j], ...)
     at random seven-leg points: rank of delta;
  3. reports dim Z = dim C - rank(delta).  Five-leg cochains of the matching degree vanish
     identically (they need a determinant of five momenta that sum to zero), so there are
     no coboundaries and dim H = dim Z in this block.
Prediction written down beforehand (PROGRESS-001): dim Z = 3.
Controls: (i) the same sum without the alternating signs, which is not a differential
(expected: no "cocycles"); (ii) two primes.  A first version used a symmetric product instead
of the bracket; that product does not preserve x.k = 0, so the control was ill-posed and was
replaced.
"""
import sys, time
from itertools import permutations, product
import numpy as np

PERMS = np.array(list(permutations(range(6))), dtype=np.int64)            # 720 x 6
def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s
SIGNS = np.array([perm_sign(p) for p in PERMS], dtype=np.int64)

def orbits():
    seen = {}; reps = []
    for j in product(range(6), repeat=6):
        if any(j[i] == i for i in range(6)): continue
        if j in seen: continue
        orb = set()
        for p in PERMS:                       # relabel i -> p[i]: new map sends p[i] to p[j[i]]
            q = [0] * 6
            for i in range(6): q[p[i]] = p[j[i]]
            orb.add(tuple(q))
        rep = min(orb); reps.append(rep)
        for o in orb: seen[o] = rep
    return reps

def detmod(A, p):
    """determinants of a batch of n x n matrices modulo p (Gaussian elimination)"""
    A = A.copy() % p; B, n, _ = A.shape; det = np.ones(B, dtype=np.int64)
    for c in range(n):
        piv = np.argmax(A[:, c:, c] != 0, axis=1) + c
        ok = A[np.arange(B), piv, c] != 0
        det = np.where(ok, det, 0)
        swap = piv != c
        rows_c = A[np.arange(B), c].copy(); rows_p = A[np.arange(B), piv].copy()
        A[np.arange(B), c] = rows_p; A[np.arange(B), piv] = rows_c
        det = np.where(swap, (-det) % p, det)
        d = A[:, c, c]
        det = det * d % p
        inv = np.array([pow(int(v), p - 2, p) if v else 0 for v in d], dtype=np.int64)
        for r in range(c + 1, n):
            f = A[:, r, c] * inv % p
            A[:, r] = (A[:, r] - f[:, None] * A[:, c]) % p
    return det

def rank_mod(M, p):
    M = M.copy() % p; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]: piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        nz = np.nonzero(M[:, c])[0]
        for i in nz:
            if i != r: M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == rows: break
    return r

def random_legs(rng, B, n, p):
    """B configurations of n vector legs with total momentum zero and x.k = 0, modulo p"""
    k = rng.integers(1, p, size=(B, n, 5), dtype=np.int64)
    k[:, n - 1] = (-k[:, :n - 1].sum(axis=1)) % p
    x = rng.integers(1, p, size=(B, n, 5), dtype=np.int64)
    dot = (x[:, :, :4] * k[:, :, :4] % p).sum(axis=2) % p
    inv = np.vectorize(lambda v: pow(int(v), p - 2, p))(k[:, :, 4]).astype(np.int64)
    x[:, :, 4] = (-dot * inv) % p
    assert not ((x * k % p).sum(axis=2) % p).any()
    return k, x

def evaluate(k, x, reps, p):
    """values of all candidate cochains on B six-leg configurations: array (B, len(reps) + 1)"""
    B = k.shape[0]
    M = np.einsum("bic,bjc->bij", x % p, k % p) % p if False else ((x[:, :, None, :] * k[:, None, :, :]) % p).sum(axis=3) % p   # M[b,i,j] = x_i.k_j
    Delta = detmod(k[:, :5, :], p)
    out = np.zeros((B, len(reps) + 1), dtype=np.int64)
    for g, j in enumerate(reps):
        acc = np.ones((B, 720), dtype=np.int64)
        for i in range(6):
            acc = acc * M[:, PERMS[:, i], PERMS[:, j[i]]] % p
        out[:, g] = acc.sum(axis=1) % p * Delta % p
    # type B: Delta^2 * sum_sigma sgn det(x_{s1..s5}) M[s6, s1]
    dx = np.zeros((B, 6), dtype=np.int64)
    for m in range(6):
        idx = [i for i in range(6) if i != m]
        dx[:, m] = detmod(x[:, idx, :], p)
    accB = np.zeros(B, dtype=np.int64)
    for m in range(6):
        idx = [i for i in range(6) if i != m]
        # det(x_{sigma(1..5)}) with sigma(6) = m: the 120 orderings of idx give sign * det(x_idx); the sign of the
        # full permutation (idx ordering followed by m) and the factor M[m, first of the ordering]
        for a, first in enumerate(idx):
            # orderings of idx with `first` in first place: 24 of them; sum of sgn(sigma) * sgn(ordering) is
            # 24 * sgn of the permutation (idx sorted, m), because det absorbs the ordering sign
            sgn = perm_sign(idx + [m])
            accB = (accB + 24 * sgn * dx[:, m] % p * M[:, m, first]) % p
    out[:, -1] = accB * Delta % p * Delta % p
    return out

def delta(k7, x7, reps, p, lie=True):
    """(delta c) on B seven-leg configurations: array (B, n_candidates)"""
    B = k7.shape[0]; tot = None
    for i in range(7):
        for j in range(i + 1, 7):
            xi, xj, ki, kj = x7[:, i], x7[:, j], k7[:, i], k7[:, j]
            a = (xi * kj % p).sum(axis=1) % p; b = (xj * ki % p).sum(axis=1) % p
            xm = (a[:, None] * xj - b[:, None] * xi) % p                   # [X_i, X_j]
            km = (ki + kj) % p
            rest = [m for m in range(7) if m not in (i, j)]
            k6 = np.concatenate([km[:, None, :], k7[:, rest, :]], axis=1)
            x6 = np.concatenate([xm[:, None, :], x7[:, rest, :]], axis=1)
            v = evaluate(k6, x6, reps, p) * ((-1) ** (i + j) if lie else 1) % p     # control (lie=False): the alternating signs dropped
            tot = v if tot is None else (tot + v) % p
    return tot

def main():
    t0 = time.time()
    reps = orbits()
    print("type-A maps without fixed points, up to relabelling: %d; plus 1 candidate of type B" % len(reps))
    for p in (2147483629, 2147483587):
        rng = np.random.default_rng(p % 1000003)
        k, x = random_legs(rng, 3 * len(reps), 6, p)
        V = evaluate(k, x, reps, p)
        # antisymmetry check on the first configurations: swap legs 0 and 1
        ks, xs = k[:8].copy(), x[:8].copy(); ks[:, [0, 1]] = ks[:, [1, 0]]; xs[:, [0, 1]] = xs[:, [1, 0]]
        assert ((evaluate(ks, xs, reps, p) + V[:8]) % p == 0).all(), "candidates are not antisymmetric"
        dimC = rank_mod(V, p)
        k7, x7 = random_legs(rng, 2 * len(reps), 7, p)
        D = delta(k7, x7, reps, p)
        rD = rank_mod(D, p)
        Dc = delta(k7, x7, reps, p, lie=False)
        rc = rank_mod(Dc, p)
        print("prime %d: dim C = %d (type B column nonzero: %s); rank delta = %d; dim Z = dim H = %d;  control without the alternating signs: rank %d, 'cocycles' %d"
              % (p, dimC, bool(V[:, -1].any()), rD, dimC - rD, rc, dimC - rc))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
