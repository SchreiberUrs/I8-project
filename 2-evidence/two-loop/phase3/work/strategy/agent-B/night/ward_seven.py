#!/usr/bin/env python3
"""The seven-leg tensor: the release's defining equations in the twisted positive spaces,
and the comparison with the second-order equation of E(5,10).

Strategy agent B, I8 project, night task (FOLLOWUP-005, item 2).   python3 -B ward_seven.py [all]

The release characterizes its seven-leg tensor as the solution, unique up to scale, of the ten
Ward equations (the constant two-forms b acting on the legs) on the 67 + 585 + 497 + 31 = 1180
positive coordinates (component.tex: 1,299 equations, a 1,179-minor).  Here:
  A. the same equations on my positive cochain spaces with 1, 3, 5 forms, and with the argument
     `all` also 7 forms (slow: about 11 minutes for that block), at random points and random b = p ^ q:
         (q_b c)(s_1..s_7) = sum over vector legs of -/+ c(.., [b, X_m] as a form, ..)
                           + sum over form legs of c(.., [b, F_i] as a vector, ..),
     [b, X] = -L_X b (potential (x.q) p - (x.p) q),   [b, F] = vector Z with i_Z vol = b ^ F.
     Output: rank and nullity.
  B. the second-order equation of E(5,10) in the leading block, delta_V c7 + (1/2) O2[c4, c4] = 0,
     solved in the same basis of the 67 positive cochains with one form.
  C. comparison: is the solution of B proportional to the one-form block of the solution of A?
     Control: a random vector in the 67-dimensional space, and the solution of B for a wrong source.
"""
import time
import numpy as np
import ambiguity_a0 as A0
from ambiguity_blocks import rand_cfg, delta_V, rank, P
from ambiguity_a2 import det5, nullspace
from positive_dims import PositiveBlock
from second_order_lead import square

E5 = np.eye(5, dtype=np.int64)
dotp = lambda u, v: (u * v % P).sum(axis=1) % P

def solve_mod(A, b):
    """one solution x of A x = b modulo P (A with full column rank), or None"""
    M = np.concatenate([A % P, b.reshape(-1, 1) % P], axis=1); rows, cols = M.shape; n = cols - 1; r = 0
    for c in range(n):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: return None
        i = r + nz[0]; M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), P - 2, P) % P
        others = np.nonzero(M[:, c])[0]; others = others[others != r]
        M[others] = (M[others] - M[others, c][:, None] * M[r][None, :]) % P
        r += 1
    if M[r:, -1].any(): return None
    return M[:n, -1].copy()

def nullspace_fast(M):
    M = M.copy() % P; rows, cols = M.shape; r = 0; piv = []
    for c in range(cols):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]; M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), P - 2, P) % P
        others = np.nonzero(M[:, c])[0]; others = others[others != r]
        M[others] = (M[others] - M[others, c][:, None] * M[r][None, :]) % P
        piv.append(c); r += 1
        if r == rows: break
    free = [c for c in range(cols) if c not in piv]; N = np.zeros((cols, len(free)), dtype=np.int64)
    for n, f in enumerate(free):
        N[f, n] = 1
        for rr, c in enumerate(piv): N[c, n] = (-M[rr, f]) % P
    return N, len(piv)

def main():
    t0 = time.time(); rng = np.random.default_rng(2026)
    blocks = {}; offs = {}; tot = 0
    import sys
    spec = [(1, 400, 150), (3, 1000, 150), (5, 1000, 150)] + ([(7, 200, 25)] if "all" in sys.argv else [])
    for a, pts, bat in spec:
        blk = PositiveBlock(a, 7 - a, (28 + 1 + a) // 2); basis, hist = blk.span(rng, pts, batch=bat, patience=3)
        blocks[a] = (blk, basis); offs[a] = tot; tot += len(basis)
        print("positive cochains with %d forms: dim %d   (%.0f s)" % (a, len(basis), time.time() - t0), flush=True)
    rows = []
    for ap, B in ((0, 160), (2, 720), (4, 720)) + (((6, 220),) if 7 in blocks else ()):
        nV = 7 - ap
        kF, aF, kV, xV = rand_cfg(rng, B, ap, nV)
        p = rng.integers(1, P, size=(B, 5), dtype=np.int64); q = rng.integers(1, P, size=(B, 5), dtype=np.int64)
        M = np.zeros((B, tot), dtype=np.int64)
        if ap + 1 in blocks:                                    # a vector leg becomes a form
            blk, basis = blocks[ap + 1]
            for m in range(nV):
                xp = dotp(xV[:, m], p); xq = dotp(xV[:, m], q)
                an = (xq[:, None] * p - xp[:, None] * q) % P
                rest = [j for j in range(nV) if j != m]
                tabs = blk.tables((np.concatenate([kF, kV[:, m:m + 1]], axis=1), np.concatenate([aF, an[:, None]], axis=1), kV[:, rest], xV[:, rest]))
                sgn = (-1) ** (m + 1)
                for c, t in enumerate(basis):
                    M[:, offs[ap + 1] + c] = (M[:, offs[ap + 1] + c] + sgn * blk.eval(t, tabs)) % P
        if ap - 1 in blocks:                                    # a form leg becomes a vector
            blk, basis = blocks[ap - 1]
            for i in range(ap):
                Z = np.stack([det5(np.stack([np.broadcast_to(E5[mm], (B, 5)), p, q, kF[:, i], aF[:, i]], axis=1)) for mm in range(5)], axis=1)
                assert not dotp(Z, kF[:, i]).any()
                rest = [j for j in range(ap) if j != i]
                tabs = blk.tables((kF[:, rest], aF[:, rest], np.concatenate([kF[:, i:i + 1], kV], axis=1), np.concatenate([Z[:, None], xV], axis=1)))
                for c, t in enumerate(basis):
                    M[:, offs[ap - 1] + c] = (M[:, offs[ap - 1] + c] + blk.eval(t, tabs)) % P
        rows.append(M)
        print("Ward equations on %d forms and %d vectors: %d points   (%.0f s)" % (ap, nV, B, time.time() - t0), flush=True)
    W = np.concatenate(rows, axis=0)
    N, r = nullspace_fast(W)
    print("A. Ward system: %d equations, %d unknowns (blocks with forms: %s), rank %d, nullity %d   (%.0f s)" % (W.shape[0], tot, ", ".join(str(a) for a in sorted(blocks)), r, tot - r, time.time() - t0), flush=True)
    # rank of the first two equation types alone, on the blocks 1 and 3
    r0 = rank(rows[0][:, :len(blocks[1][1])])
    print("   equations with no forms alone, on the block with one form: rank %d of %d" % (r0, len(blocks[1][1])))
    # B. second-order equation in the leading block
    blk1, b1 = blocks[1]; D1 = len(b1)
    cfg8 = rand_cfg(rng, D1 + 60, 1, 7)
    Dm = np.stack([delta_V(lambda c, t=t: blk1.eval(t, blk1.tables(c)), 1, 6)(cfg8) for t in b1], axis=1)
    sols = {}
    for name, f in (("c4*c4", square("c4", "c4")), ("c2sq*c2sq", square("c2sq", "c2sq"))):
        sols[name] = solve_mod(Dm, (-f(cfg8)) % P)
        print("B. delta_V c7 = -O2[%s]: %s" % (name, "solved, unique" if sols[name] is not None else "no solution"), flush=True)
    # C. comparison
    if N.shape[1] >= 1 and sols["c4*c4"] is not None:
        lead = N[:D1, :]
        y = sols["c4*c4"].reshape(-1, 1)
        rl = rank(lead); rj = rank(np.concatenate([lead, y], axis=1))
        rnd = rng.integers(1, P, size=(D1, 1), dtype=np.int64)
        print("C. one-form block of the Ward solutions: rank %d; with the E(5,10) solution appended: rank %d  ->  %s"
              % (rl, rj, "the E(5,10) solution lies in the span of the Ward solutions" if rj == rl else "NOT in the span"))
        print("   control, a random vector appended: rank %d" % rank(np.concatenate([lead, rnd], axis=1)))
    print("seconds: %.0f" % (time.time() - t0))
    return blocks, offs, N, sols["c4*c4"]

if __name__ == "__main__":
    main()
