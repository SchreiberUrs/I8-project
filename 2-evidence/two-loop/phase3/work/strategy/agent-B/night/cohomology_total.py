#!/usr/bin/env python3
"""Cohomology of the full differential delta = delta_V + delta_F in one leg sector.

Strategy agent B, I8 project, night task (FOLLOWUP-004, items 1 and 2).

    python3 -B cohomology_total.py check     (delta_V + delta_F)^2 = 0 on sample cochains
    python3 -B cohomology_total.py 6         six legs, even form count: the one-loop ambiguity
    python3 -B cohomology_total.py 5         five legs, odd form count: first-order deformations
                                             (expected: one class, the released quintic), with
                                             the identification of its leading block

Cochains with N legs and a forms have  d = 7(N-3)/2 + 1/2 + a/2  momenta (from the three
gradings, night/PROGRESS-001.md); gauge parameters have N - 1 legs and one momentum less.
delta_F f (.., F_i, F_j, ..) = sum over pairs of forms of f(Z_ij, ...), Z_ij the vector field
with i_Z vol = F_i ^ F_j.  The sign and normalization of delta_F relative to delta_V do not
affect dimensions (rescaling the forms by a constant changes them).
"""
import sys, time
from itertools import combinations
import numpy as np
import ambiguity_blocks as AB
from ambiguity_blocks import Block, rand_cfg, delta_V, rank, P
from ambiguity_a2 import det5, nullspace

E5 = np.eye(5, dtype=np.int64)
def delta_F(f, nF, nV):
    """f on (nF forms, nV vectors), nV >= 1.  Returns delta_F f on (nF + 2, nV - 1) legs."""
    def g(cfg):
        kF, aF, kV, xV = cfg; B = kF.shape[0]; tot = 0
        for i, j in combinations(range(nF + 2), 2):
            Z = np.stack([det5(np.stack([np.broadcast_to(E5[m], (B, 5)), kF[:, i], aF[:, i], kF[:, j], aF[:, j]], axis=1)) for m in range(5)], axis=1)
            kz = (kF[:, i] + kF[:, j]) % P
            rest = [q for q in range(nF + 2) if q not in (i, j)]
            tot = (tot + f((kF[:, rest], aF[:, rest], np.concatenate([kz[:, None], kV], axis=1), np.concatenate([Z[:, None], xV], axis=1)))) % P
        return tot
    return g

def deg(N, a): 
    two_d = 7 * (N - 3) + 1 + a
    assert two_d % 2 == 0
    return two_d // 2

def bases(N, parity, rng, shift=0, points=900):
    """bases of the blocks with N legs (form count of the given parity); shift = -1 for gauge parameters"""
    out = {}
    for a in range(parity, N + 1, 2):
        d = deg(N - shift, a) + shift if shift else deg(N, a)
        nV = N - a
        if (a + d - nV) % 5 or a + d - nV <= 0: out[a] = (None, []); continue
        blk = Block(a, nV, d); b, hist = blk.span(rng, points)
        out[a] = (blk, b)
        print("   %d legs, %d forms, degree %d: dim %d  (sampled %d)" % (N, a, d, len(b), hist[-1][0] if hist else 0), flush=True)
    return out

def fun(blk, terms): return lambda cfg: blk.eval(terms, blk.tables(cfg))

def delta_matrix(src, N, parity, rng, margin=40):
    """evaluations of delta of all basis elements of the N-leg blocks at random (N+1)-leg points, all target blocks stacked"""
    cols = [(a, t) for a in sorted(src) for t in src[a][1]]
    ncol = len(cols); rows = []
    for at in range(parity, N + 2, 2):
        nVt = N + 1 - at
        if nVt < 0: continue
        cfg = rand_cfg(rng, ncol + margin, at, nVt)
        M = np.zeros((ncol + margin, ncol), dtype=np.int64)
        for c, (a, t) in enumerate(cols):
            blk = src[a][0]
            if a == at and N - a >= 0:
                M[:, c] = delta_V(fun(blk, t), a, N - a)(cfg)
            elif a == at - 2 and N - a >= 1:
                M[:, c] = delta_F(fun(blk, t), a, N - a)(cfg)
        rows.append(M)
    return np.concatenate(rows, axis=0), cols

def total(N, parity, rng):
    t0 = time.time()
    print("cochains:"); C = bases(N, parity, rng)
    print("gauge parameters:"); G = bases(N - 1, parity, rng, shift=-1, points=500)
    dimC = sum(len(C[a][1]) for a in C)
    Dm, cols = delta_matrix(C, N, parity, rng)
    rD = rank(Dm)
    Bm, gcols = delta_matrix(G, N - 1, parity, rng) if any(G[a][1] for a in G) else (np.zeros((1, 1), dtype=np.int64), [])
    rB = rank(Bm) if gcols else 0
    print("total: dim C = %d, rank delta = %d, cocycles %d, coboundaries %d  ->  dim H = %d    (%.0f s)"
          % (dimC, rD, dimC - rD, rB, dimC - rD - rB, time.time() - t0))
    return C, G, Dm, cols

def run_check():
    rng = np.random.default_rng(11)
    for (nF, nV, d) in ((1, 3, 7), (1, 4, 8), (2, 3, 11), (3, 2, 9)):
        blk = Block(nF, nV, d); ok = tot = 0
        for _ in range(4):
            terms = blk.sym_terms(blk.random_mono(rng))
            if not terms: continue
            f = fun(blk, terms)
            # (delta^2 f) on (nF + 2, nV) legs:  delta_V delta_F f + delta_F delta_V f ;  on (nF + 4, nV - 2): delta_F delta_F f
            cfg = rand_cfg(rng, 5, nF + 2, nV)
            v = (delta_V(delta_F(f, nF, nV), nF + 2, nV - 1)(cfg) + delta_F(delta_V(f, nF, nV), nF, nV + 1)(cfg)) % P
            w = delta_F(delta_F(f, nF, nV), nF + 2, nV - 1)(rand_cfg(rng, 5, nF + 4, nV - 2)) if nV >= 2 else np.zeros(1, dtype=np.int64)
            tot += 1; ok += int(not v.any() and not w.any())
        print("legs (%d forms, %d vectors): (delta_V delta_F + delta_F delta_V) f = 0 and delta_F delta_F f = 0 for %d of %d monomials" % (nF, nV, ok, tot))

def run_five():
    rng = np.random.default_rng(55)
    C, G, Dm, cols = total(5, 1, rng)
    # leading block (one form, four vectors) of the cocycle, against explicit functionals
    #   det(a, k1..k4) * polynomial in m_ab = x_a . k_b :   c4 -> det(m),   c2^2 -> 2 * (sum over the three pairings)
    blk1, b1 = C[1]
    N = nullspace(Dm); assert N.shape[1] == 1
    idx1 = [c for c, (a, t_) in enumerate(cols) if a == 1]
    cfg = rand_cfg(rng, 80, 1, 4); kF, aF, kV, xV = cfg
    V1 = np.stack([blk1.eval(t_, blk1.tables(cfg)) for t_ in b1], axis=1)
    lead = np.array((V1.astype(object) @ N[idx1].astype(object)) % P, dtype=np.int64)     # exact product, then reduction
    Mx = ((xV[:, :, None, :] * kV[:, None, :, :]) % P).sum(axis=3) % P
    Dt = det5(np.concatenate([aF[:, :1], kV], axis=1))
    tt = lambda i, j: Mx[:, i, j] * Mx[:, j, i] % P
    pairs = (tt(0, 1) * tt(2, 3) % P + tt(0, 2) * tt(1, 3) % P + tt(0, 3) * tt(1, 2) % P) % P    # reduce each product (int64)
    import ambiguity_a0 as A0
    c4 = A0.detmod(Mx, P); c2sq = 2 * pairs % P
    cands = (("c4  (p1^2 - 4 p2, i.e. I8)", c4), ("c2^2  (p1^2)", c2sq), ("c2^2 + 2 c4  (p2)", (c2sq + 2 * c4) % P), ("4 c2^2 - 3 (c2^2 + 2 c4)  (p1^2 - 3 p2)", (c2sq - 6 * c4) % P))
    print("   delta_V-cocycles in the block with one form: %d (dim %d, rank %d)" % (len(b1) - rank(np.stack([delta_V(fun(blk1, t_), 1, 4)(rand_cfg(rng, 40, 1, 5)) for t_ in b1], axis=1)), len(b1), 0) if False else
          "   block with one form: dim %d" % len(b1))
    print("   leading block of the unique class nonzero: %s" % bool(lead.any()))
    for name, poly in cands:
        v = (Dt * poly % P)[:, None]
        inC = rank(np.concatenate([V1, v], axis=1)) == len(b1)
        prop = rank(np.concatenate([lead, v], axis=1)) == 1
        print("   gamma ^ %-40s in the cochain space: %-5s proportional to the leading block of the class: %s" % (name, inC, prop))

if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "check"
    if arg == "check": run_check()
    elif arg == "5": run_five()
    else: total(int(arg), int(arg) % 2, np.random.default_rng(int(arg)))
