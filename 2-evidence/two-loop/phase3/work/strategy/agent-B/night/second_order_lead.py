#!/usr/bin/env python3
"""Second order, leading block: is the square of the first-order class exact?

Strategy agent B, I8 project, night task (FOLLOWUP-004, item 2, scoped).   python3 -B second_order_lead.py

First-order class of E(5,10), leading block (one form F = k ^ a, four vector fields):
    c1(F; V1..V4) = det(a, k1..k4) * det(x_a . k_b)          [ gamma ^ c4(dd mu) ]
Its square at eight legs (one form, seven vectors) is
    O2(F; V1..V7) = sum over 4-subsets I of sign(I, J) * c1(F; Y_I, V_J),
    Y_I = det(x_a . k_b)_{a,b in I} * n_I,   n_I^i = det(k_I, e_i),   the vector field l4(V_I).
The second-order equation in this block reads  delta_V c7 + (1/2) O2 = 0  with c7 a cochain
on one form and six vectors with 15 momenta.  This script
  1. checks that O2 is a delta_V-cocycle (at nine legs);
  2. builds the cochain space C7 (one form, six vectors, 15 momenta) and delta_V of a basis at
     eight-leg points, and tests whether O2 lies in the image;
  3. does the same for the control gamma ^ c2^2 (the other delta_V-cocycle of the first-order
     block), and for the mixed term;
  4. counts delta_V-cocycles in C7 modulo coboundaries (uniqueness of the solution in this block).
"""
import sys, time
from itertools import combinations
import numpy as np
import ambiguity_a0 as A0
from ambiguity_blocks import Block, rand_cfg, delta_V, rank, P
from ambiguity_a2 import det5

def det4(M):
    """det of batch (B,4,4) modulo P by Laplace expansion along the first two rows"""
    tot = np.zeros(M.shape[0], dtype=np.int64)
    for i, j in combinations(range(4), 2):
        k, l = [c for c in range(4) if c not in (i, j)]
        m2 = (M[:, 0, i] * M[:, 1, j] - M[:, 0, j] * M[:, 1, i]) % P
        n2 = (M[:, 2, k] * M[:, 3, l] - M[:, 2, l] * M[:, 3, k]) % P
        tot = (tot + (-1) ** (i + j + 1) * m2 % P * n2) % P
    return tot
def pairs3(M):
    t = lambda i, j: M[:, i, j] * M[:, j, i] % P
    return (t(0, 1) * t(2, 3) % P + t(0, 2) * t(1, 3) % P + t(0, 3) * t(1, 2) % P) % P
POLY = {"c4": det4, "c2sq": pairs3}

def c1(kind):
    def f(cfg):
        kF, aF, kV, xV = cfg
        M = ((xV[:, :, None, :] * kV[:, None, :, :]) % P).sum(axis=3) % P
        return det5(np.concatenate([aF[:, :1], kV], axis=1)) * POLY[kind](M) % P
    return f
E5 = np.eye(5, dtype=np.int64)
def l4(kind, kV, xV):
    """vector field l4(V1..V4): polarization and momentum"""
    B = kV.shape[0]
    M = ((xV[:, :, None, :] * kV[:, None, :, :]) % P).sum(axis=3) % P
    n = np.stack([det5(np.concatenate([kV, np.broadcast_to(E5[i], (B, 1, 5))], axis=1)) for i in range(5)], axis=1)
    return POLY[kind](M)[:, None] * n % P, kV.sum(axis=1) % P
def square(kindA, kindB, nvec=7):
    """(F; V1..V7) -> sum_I sign c1_A(F; l4_B(V_I), V_J)"""
    fA = c1(kindA)
    def g(cfg):
        kF, aF, kV, xV = cfg; tot = 0
        for I in combinations(range(nvec), 4):
            J = [q for q in range(nvec) if q not in I]
            Y, K = l4(kindB, kV[:, list(I)], xV[:, list(I)])
            val = fA((kF, aF, np.concatenate([K[:, None], kV[:, J]], axis=1), np.concatenate([Y[:, None], xV[:, J]], axis=1)))
            tot = (tot + A0.perm_sign(list(I) + J) * val) % P
        return tot
    return g

def main():
    t0 = time.time(); rng = np.random.default_rng(77)
    srcs = {"c4*c4": square("c4", "c4"), "c2sq*c2sq": square("c2sq", "c2sq"),
            "c4*c2sq + c2sq*c4": (lambda cfg: (square("c4", "c2sq")(cfg) + square("c2sq", "c4")(cfg)) % P)}
    # 1. cocycle property at nine legs
    cfg9 = rand_cfg(rng, 4, 1, 8)
    for name, f in srcs.items():
        v = delta_V(f, 1, 7)(cfg9); w = f(rand_cfg(rng, 4, 1, 7))
        print("O2[%s]: nonzero %s; delta_V O2 = 0 at nine legs: %s" % (name, bool(w.any()), not v.any()), flush=True)
    # 2. the cochain space C7 and its image
    blk = Block(1, 6, 15)
    basis, hist = blk.span(rng, 1100, batch=150, patience=3)
    D7 = len(basis)
    print("C7 (one form, six vectors, 15 momenta): dim %d; sampling %s   (%.0f s)" % (D7, hist[-4:], time.time() - t0), flush=True)
    cfg8 = rand_cfg(rng, D7 + 50, 1, 7)
    Dm = np.stack([delta_V(lambda c, t=t: blk.eval(t, blk.tables(c)), 1, 6)(cfg8) for t in basis], axis=1)
    rD = rank(Dm)
    print("delta_V on C7: rank %d; delta_V-cocycles %d   (%.0f s)" % (rD, D7 - rD, time.time() - t0), flush=True)
    vals = {}
    for name, f in srcs.items():
        v = f(cfg8)[:, None]; vals[name] = v
        print("   O2[%s] in the image of delta_V: %s" % (name, rank(np.concatenate([Dm, v], axis=1)) == rD))
    r2 = rank(np.concatenate([Dm, vals["c2sq*c2sq"], vals["c4*c2sq + c2sq*c4"]], axis=1))
    print("   rank with both control terms appended: %d (against %d): %s" % (r2, rD,
          "no combination of the two control terms is exact" if r2 == rD + 2 else "a combination of the two control terms is exact"))
    # 4. coboundaries from six legs (one form, five vectors, 14 momenta)
    six = Block(1, 5, 14)
    b6, h6 = six.span(rng, 600)
    rB = 0
    if b6:
        cfg7 = rand_cfg(rng, D7 + 50, 1, 6)
        Bm = np.stack([delta_V(lambda c, t=t: six.eval(t, six.tables(c)), 1, 5)(cfg7) for t in b6], axis=1)
        rB = rank(Bm)
    print("gauge parameters (one form, five vectors, 14 momenta): dim %d, rank of delta_V %d;  H(delta_V) at seven legs, one form: %d - %d - %d = %d"
          % (len(b6), rB, D7, rD, rB, D7 - rD - rB))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
