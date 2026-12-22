#!/usr/bin/env python3
"""Timing prototype: one labelled oriented two-loop theta term of the twisted model.

Strategy agent B, I8 project, for RESPONSE-001, item 2(b).

WHAT THIS IS.  A brute-force, exact-modulo-p evaluation of ONE labelled term of
shape (1,6,6) with five vertices J = gamma d gamma d gamma and seven vertices
mu mu d gamma (nine external gamma, one external mu), on the released ten
holomorphic momenta, with generic integer polarizations.  Its purpose is to
measure (i) the cost of one numerator evaluation and (ii) the cost of one term
with a brute-force exact integration, so that the forecast for P1 rests on a
measured kernel.

WHAT THIS IS NOT.  The vertex tensors are my reading of the cubic vertices of
arXiv:2111.03049 without normalization, signs or symmetry factors; the
polarizations are not the released test rows; no physical value is computed.
The number printed has no meaning beyond "this term does not vanish".

Integral (formula of work/two-loop-strategy/TWO-LOOP-PROOFS.md, section
"Exact two-loop Schwinger moments in the minimal twisted model"):

   I = (D/4) E_{x ~ Dir(1/2,1/2,1/2)} [ prod_a x_a^(5-m_a)
           int_{prod_a Delta_{m_a}} N(k(x,f)) df ],
   k_{a,e} = q_{a,e} + y_a,   y_a = -qbar_a + x_a sum_b qbar_b,
   qbar_a = sum_e f_e q_{a,e},  simplex volumes 1/m_a!.

Integration: Grundmann-Moeller rule of degree 9 on each five-simplex (210
rational nodes), interpolation in (x1,x2) on a triangular lattice followed by
exact Dirichlet moments.  All arithmetic modulo a prime below 2^26 (int64).
The quadrature is validated on monomials and on the scalar moment 1/633600.
"""
import itertools, sys, time
from fractions import Fraction as Fr
from math import comb, factorial
import numpy as np

P = 67108859
inv = lambda a: pow(int(a) % P, P - 2, P)
fm = lambda q: (Fr(q).numerator % P) * inv(Fr(q).denominator) % P

# ---------------- Grundmann-Moeller rule on the n-simplex, degree 2s+1
def gm_rule(n, s):
    d = 2 * s + 1
    pts, wts = [], []
    for i in range(s + 1):
        w = Fr((-1) ** i * (d + n - 2 * i) ** d, 2 ** (2 * s) * factorial(i) * factorial(d + n - i))
        for beta in itertools.product(range(s - i + 1), repeat=n + 1):
            if sum(beta) == s - i:
                pts.append([Fr(2 * b + 1, d + n - 2 * i) for b in beta])
                wts.append(w)
    return pts, wts     # barycentric points (n+1 coordinates), weights for volume 1/n!

def check_gm(n, s):
    pts, wts = gm_rule(n, s)
    import random
    random.seed(1)
    for _ in range(40):
        al = [0] * (n + 1)
        for _ in range(random.randint(0, 2 * s + 1)):
            al[random.randrange(n + 1)] += 1
        exact = Fr(1)
        for a in al: exact *= factorial(a)
        exact /= factorial(n + sum(al))
        num = sum(w * np.prod([p[j] ** al[j] for j in range(n + 1)]) for p, w in zip(pts, wts))
        assert num == exact, (al, num, exact)
    return len(pts)

def dirichlet_moment(a, b, c):       # E[x1^a x2^b x3^c], Dir(1/2,1/2,1/2)
    def poch(x, k):
        r = Fr(1)
        for i in range(k): r *= (x + i)
        return r
    return poch(Fr(1, 2), a) * poch(Fr(1, 2), b) * poch(Fr(1, 2), c) / poch(Fr(3, 2), a + b + c)

# ---------------- external data
E = np.eye(5, dtype=np.int64)
mom = [E[0], E[0], E[1], E[1], E[2], E[3], E[0] + E[1] + E[2] + E[3], E[0] - E[1] + E[3],
       E[4], -4 * E[0] - 2 * E[1] - 2 * E[2] - 3 * E[3] - E[4]]
assert not np.any(sum(mom))
rng = np.random.default_rng(20261121)
pol = [rng.integers(-9, 10, size=5) for _ in range(10)]       # covectors a (gamma legs) / vector v (mu leg)

# Levi-Civita
eps = np.zeros((5,) * 5, dtype=np.int64)
for perm in itertools.permutations(range(5)):
    sgn = 1
    for i in range(5):
        for j in range(i + 1, 5):
            if perm[i] > perm[j]: sgn = -sgn
    eps[perm] = sgn

# pattern for shape (1,6,6), see RESPONSE-001:
#   hub H1 = BF (mu on path 1, mu on path 2, gamma on path 3), hub H2 = J
#   path 2 interior: J, BF, J, BF, BF* (BF* carries the external mu)
#   path 3 interior: BF, J, BF, J, BF
path2 = [0, 2, 4, 5, 8]          # legs: e1, e2, e3, e4, e5  (leg 8, momentum e5, is the mu leg at BF*)
path3 = [1, 3, 6, 7, 9]
v_mu = pol[8].copy(); v_mu[4] = 0                 # v . h = 0 for h = e5
types2 = ["J", "B", "J", "B", "Bstar"]
types3 = ["B", "J", "B", "J", "B"]

def numerators(y1, y2, y3):
    """Batched numerator.  y_a: arrays (n,5) of path momenta offsets, modulo P."""
    n = y2.shape[0]
    def chain(path, types, y):
        q = np.zeros(5, dtype=np.int64)
        mats = []
        for leg, t in zip(path, types):
            h = mom[leg] % P; a = pol[leg] % P
            q = q + mom[leg]                       # accumulated momentum after this vertex
            kout = (q[None, :] + y) % P            # momentum on the outgoing edge
            if t == "B":                           # M_{ij} = h_i a_j - h_j a_i (constant)
                M = (np.outer(h, a) - np.outer(a, h)) % P
                mats.append(np.broadcast_to(M, (n, 5, 5)))
            elif t == "J":                         # N^{im} = eps^{ijklm} h_j a_k kout_l
                T = np.einsum("ijklm,j,k->ilm", eps, h, a) % P
                mats.append(np.einsum("ilm,nl->nim", T, kout) % P)
            else:                                  # Bstar: R_j^n = (v.k) delta_j^n - k_j v^n, k on the gamma edge (incoming)
                kin = ((q - mom[leg])[None, :] + y) % P
                vk = (kin @ (v_mu % P)) % P
                R = (vk[:, None, None] * E[None] - kin[:, :, None] * (v_mu % P)[None, None, :]) % P
                mats.append(np.transpose(R, (0, 2, 1)))   # stored as [gamma index, mu index]
        out = mats[0]
        for M in mats[1:]:
            out = np.matmul(out, M) % P
        return out
    C2 = chain(path2, types2, y2)                  # (n,5,5): index at H1 end, index at H2 end
    C3 = chain(path3, types3, y3)
    # H1 = BF: coefficient of mu^i (path 1) mu^j (path 2) gamma_n (path 3): p_i delta_j^n - p_j delta_i^n, p = y3 (first edge of path 3)
    # H2 = J: eps^{i j k l m} with slots i (path 1), k (path 2), m (path 3); momenta j: last edge of path 2, l: last edge of path 3
    k2 = y2 % P                                    # momenta on the last edges of paths 2 and 3: offsets plus the path totals
    k3 = y3 % P
    H2 = np.einsum("ijklm,nj,nl->nikm", eps, (k2 + sum(mom[l] for l in path2)) % P, (k3 + sum(mom[l] for l in path3)) % P) % P
    # contraction: path 1 is a single edge: index i of H1 with index i of H2
    #   term A: p_i delta_j^n :  sum_i p_i H2[i,k,m] C2[j,k] C3[j,m]
    t1 = np.einsum("ni,nikm->nkm", y3 % P, H2) % P                    # (n,k,m)
    W = np.matmul(np.transpose(C2, (0, 2, 1)), C3) % P                # (n,k,m) = sum_j C2[j,k] C3[j,m]
    A = np.einsum("nkm,nkm->n", t1, W) % P
    #   term B: - p_j delta_i^n : - sum_{i,j} p_j H2[i,k,m] C2[j,k] C3[i,m]
    u = np.einsum("nj,njk->nk", y3 % P, C2) % P                       # (n,k)
    Z = np.einsum("nikm,nim->nk", H2, C3) % P                         # (n,k)
    B = np.einsum("nk,nk->n", u, Z) % P
    return (A - B) % P

def main():
    t0 = time.time()
    npts = check_gm(5, 4)
    pts, wts = gm_rule(5, 4)
    F = np.array([[fm(c) for c in p] for p in pts], dtype=np.int64)       # (210,6) barycentric
    Wt = np.array([fm(w) for w in wts], dtype=np.int64)
    # accumulated momenta on the 6 edges of each path (zero on the first edge)
    def acc(path):
        q = np.zeros((6, 5), dtype=np.int64)
        for e, leg in enumerate(path, start=1):
            q[e] = q[e - 1] + mom[leg]
        return q % P
    Q2, Q3 = acc(path2), acc(path3)
    qb2 = (F @ Q2) % P                                                   # (210,5)
    qb3 = (F @ Q3) % P
    QB2 = np.repeat(qb2, npts, axis=0); QB3 = np.tile(qb3, (npts, 1))    # (44100,5)
    WW = (np.repeat(Wt, npts) * np.tile(Wt, npts)) % P
    S = (QB2 + QB3) % P
    DX = 9                                                               # degree in (x1,x2) used for interpolation
    lattice = [(Fr(i, DX), Fr(j, DX)) for i in range(DX + 1) for j in range(DX + 1 - i)]
    monos = [(a, b) for a in range(DX + 1) for b in range(DX + 1 - a)]
    def integrate(numer):
        vals = []
        nev = 0
        for (x1, x2) in lattice:
            x3 = 1 - x1 - x2
            y1 = (fm(x1) * S) % P
            y2 = (-QB2 + fm(x2) * S) % P
            y3 = (-QB3 + fm(x3) * S) % P
            vals.append(int(np.sum((numer(y1, y2, y3) * WW) % P) % P))
            nev += S.shape[0]
        # interpolate polynomial in (x1,x2) of degree <= DX: solve Vandermonde modulo P
        V = [[fm(x1 ** a * x2 ** b) for (a, b) in monos] for (x1, x2) in lattice]
        M = [row + [v] for row, v in zip(V, vals)]
        nn = len(monos)
        for c in range(nn):
            piv = next(i for i in range(c, nn) if M[i][c])
            M[c], M[piv] = M[piv], M[c]
            iv = inv(M[c][c]); M[c] = [(v * iv) % P for v in M[c]]
            for i in range(nn):
                if i != c and M[i][c]:
                    f = M[i][c]; M[i] = [(vi - f * vc) % P for vi, vc in zip(M[i], M[c])]
        coef = [M[i][nn] for i in range(nn)]
        # exact Dirichlet moments with the extra factor x1^5 (shape (1,6,6): exponents 5-m_a = 5,0,0)
        tot = 0
        for (a, b), cf in zip(monos, coef):
            tot = (tot + cf * fm(dirichlet_moment(a + 5, b, 0))) % P
        return tot, nev
    # validation: N = 1 must give E[x1^5]/(5!5!) = (1/11)/14400, and with the factor 1/4: 1/633600
    one, _ = integrate(lambda y1, y2, y3: np.ones(y2.shape[0], dtype=np.int64))
    assert (one * inv(4)) % P == fm(Fr(1, 633600)), "scalar moment check failed"
    t1 = time.time()
    val, nev = integrate(numerators)
    t2 = time.time()
    print("quadrature validated (GM degree 9 on the 5-simplex: %d nodes; scalar moment 1/633600 reproduced)" % npts)
    print("one labelled term, shape (1,6,6), brute force, one prime: %.1f s for %d numerator evaluations (%.2f microseconds each)"
          % (t2 - t1, nev, 1e6 * (t2 - t1) / nev))
    print("value modulo %d (no physical meaning): %d  -> nonzero: %s" % (P, val, val != 0))
    print("setup and validation: %.1f s; total %.1f s" % (t1 - t0, t2 - t0))

if __name__ == "__main__":
    main()
