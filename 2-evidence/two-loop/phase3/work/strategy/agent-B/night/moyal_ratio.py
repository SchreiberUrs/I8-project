#!/usr/bin/env python3
"""The number 3/10 from the twisted side.

Strategy agent B, I8 project, night task (FOLLOWUP-006, item 1).   python3 -B moyal_ratio.py

Channel (the release's note of 9 November, "plane Hamiltonian channel"): Hamiltonian vector
fields X_f = J grad f of a plane, f = exp(k.u), in a background of closed two-forms C with
linear coefficients in the three transverse directions.  There the deformed bracket of two plane
Hamiltonians is X_{F(P) f g}, P = Jk.l, and the Jacobi identity forces F(z) = sinh(t z)/t.

Coefficient functions (the conventions of RESPONSE-004):  Q = Q0 + beta Q1 + beta^2 Q2, with
Q1 the first-order class of E(5,10) and Q2 the second-order term, delta c7 + O2[c5, c5] = 0.
On the channel
    Q1(X_f, X_g, C, C)       = pi1(C, C) P^3 J(k+l),
    Q2(X_f, X_g, C, C, C, C) = pi2(C, C, C, C) P^5 J(k+l),
and F(z) = z + (beta/2) pi1 z^3 + (beta^2/24) pi2 z^5.  The Moyal series has
(coefficient of z^5) = (3/10) (coefficient of z^3)^2, i.e. pi2 = (9/5) pi1^2 on equal arguments;
for four different forms:   pi2(C1..C4) = (3/5) * sum over the three pairings of pi1 pi1.
This is the released relation 10 p2 = 3 p1^2 (p_i = pi_i / (2i)!), the number in 10 c t = 3 lambda^2.

Inputs, all computed here:
  - the first-order class at five legs (cohomology_total), normalized so that its block with one
    form is det(a, k1..k4) det(x_a . k_b); its block with three forms gives pi1;
  - the seven-leg Ward solution on the positive spaces with 1, 3, 5 forms (ward_seven), scaled by
    the second-order equation in the one-form block; its block with five forms gives pi2.
A form with linear coefficients is the second-order Taylor coefficient of the Fourier mode
d(a exp(t q.w)) in t; the plane part of the output is the corresponding Taylor coefficient of
the output polarization (gradient with respect to the potential of a test form).
"""
import time
import numpy as np
import ambiguity_a0 as A0
import cohomology_total as CT
import ward_seven as WS
from ambiguity_blocks import rand_cfg, rank, P
from ambiguity_a2 import det5, nullspace
from second_order_lead import det4

inv = lambda v: pow(int(v) % P, P - 2, P)
def lincomb(blk, basis, coef, cfg):
    tabs = blk.tables(cfg); tot = np.zeros(cfg[0].shape[0], dtype=np.int64)
    for c, t in zip(coef, basis):
        c = int(c) % P
        if c: tot = (tot + c * blk.eval(t, tabs)) % P
    return tot
def taylor_coeff(vals, ts, n):
    """coefficient of t^n of the polynomial with values vals[i] at ts[i] (exact, modulo P)"""
    m = len(ts); V = [[pow(t, j, P) for j in range(m)] for t in ts]
    aug = [row + [int(v) % P] for row, v in zip(V, vals)]
    for c in range(m):
        p_ = next(i for i in range(c, m) if aug[i][c]); aug[c], aug[p_] = aug[p_], aug[c]
        iv = inv(aug[c][c]); aug[c] = [x * iv % P for x in aug[c]]
        for i in range(m):
            if i != c and aug[i][c]:
                f = aug[i][c]; aug[i] = [(x - f * y) % P for x, y in zip(aug[i], aug[c])]
    return aug[n][m]

def main():
    t0 = time.time(); rng = np.random.default_rng(606)
    # ---- first-order class, normalized on its one-form block
    C5 = CT.bases(5, 1, rng); Dm, cols = CT.delta_matrix(C5, 5, 1, rng); N5 = nullspace(Dm); assert N5.shape[1] == 1
    idx = {a: [c for c, (aa, t_) in enumerate(cols) if aa == a] for a in (1, 3, 5)}
    cfg = rand_cfg(rng, 6, 1, 4); kF, aF, kV, xV = cfg
    M = ((xV[:, :, None, :] * kV[:, None, :, :]) % P).sum(axis=3) % P
    target = det5(np.concatenate([aF[:, :1], kV], axis=1)) * det4(M) % P
    actual = lincomb(C5[1][0], C5[1][1], N5[idx[1], 0], cfg)
    sc = [int(t_) * inv(a_) % P for t_, a_ in zip(target, actual)]; assert len(set(sc)) == 1, "one-form block is not det * det"
    N5 = N5[:, 0] * sc[0] % P
    c53 = lambda cfg: lincomb(C5[3][0], C5[3][1], N5[idx[3]], cfg)
    print("first-order class normalized   (%.0f s)" % (time.time() - t0), flush=True)
    # ---- seven-leg tensor: Ward solution scaled by the second-order equation in the one-form block
    blocks, offs, N7, y = WS.main()
    D1 = len(blocks[1][1]); lam = {int(y[i]) * inv(N7[i, 0]) % P for i in range(D1) if N7[i, 0]}
    assert len(lam) == 1, "Ward solution and second-order solution are not proportional"
    lam = lam.pop(); W = N7[:, 0] * lam % P
    blk5, b5 = blocks[5]; n5 = len(b5)
    c75 = lambda cfg: lincomb(blk5, b5, W[offs[5]:offs[5] + n5], cfg)
    print("seven-leg tensor scaled   (%.0f s)" % (time.time() - t0), flush=True)
    # ---- the channel
    for trial in range(2):
        z = np.zeros(5, dtype=np.int64)
        k = z.copy(); l = z.copy(); k[:2] = rng.integers(1, P, 2); l[:2] = rng.integers(1, P, 2)
        xf = np.array([k[1], (-k[0]) % P, 0, 0, 0], dtype=np.int64); xg = np.array([l[1], (-l[0]) % P, 0, 0, 0], dtype=np.int64)
        Pz = int((xf * l % P).sum() % P)                                     # P = Jk . l
        Jkl = (xf + xg) % P
        q = np.zeros((4, 5), dtype=np.int64); a = np.zeros((4, 5), dtype=np.int64)
        q[:, 2:] = rng.integers(1, P, (4, 3)); a[:, 2:] = rng.integers(1, P, (4, 3))
        E = np.eye(5, dtype=np.int64)
        def out5(i, j, T=10):
            """Taylor coefficient t1^2 t2^2 of the output polarization of Q1(X_f, X_g, F(t1 q_i), F(t2 q_j))"""
            ts = list(range(1, T + 1)); Y = []
            for m in range(5):
                grid = [(t1, t2) for t1 in ts for t2 in ts]; B = len(grid)
                kF = np.zeros((B, 3, 5), dtype=np.int64); aF = np.zeros((B, 3, 5), dtype=np.int64)
                for b, (t1, t2) in enumerate(grid):
                    kF[b, 1] = t1 * q[i] % P; kF[b, 2] = t2 * q[j] % P
                    kF[b, 0] = (-(k + l + kF[b, 1] + kF[b, 2])) % P
                    aF[b, 0] = E[m]; aF[b, 1] = a[i]; aF[b, 2] = a[j]
                kV = np.broadcast_to(np.stack([k, l]), (B, 2, 5)).copy(); xV = np.broadcast_to(np.stack([xf, xg]), (B, 2, 5)).copy()
                v = c53((kF, aF, kV, xV)).reshape(T, T)
                inner = [taylor_coeff(v[r], ts, 2) for r in range(T)]          # in t2, for each t1
                Y.append(taylor_coeff(inner, ts, 2))
            return Y
        def out7(T=18):
            ts = list(range(1, T + 1)); Y = []; low = 0
            for m in range(5):
                B = T
                kF = np.zeros((B, 5, 5), dtype=np.int64); aF = np.zeros((B, 5, 5), dtype=np.int64)
                for b, t in enumerate(ts):
                    for i in range(4): kF[b, 1 + i] = t * q[i] % P; aF[b, 1 + i] = a[i]
                    kF[b, 0] = (-(k + l + kF[b, 1:].sum(axis=0))) % P; aF[b, 0] = E[m]
                kV = np.broadcast_to(np.stack([k, l]), (B, 2, 5)).copy(); xV = np.broadcast_to(np.stack([xf, xg]), (B, 2, 5)).copy()
                v = c75((kF, aF, kV, xV))
                low += sum(1 for n in range(8) if taylor_coeff(v, ts, n))
                Y.append(taylor_coeff(v, ts, 8))
            return Y, low
        def read(Y, power):
            """Y = pi * P^power * J(k+l): returns pi, and whether Y is proportional to J(k+l)"""
            pis = {int(Y[m]) * inv(pow(Pz, power, P) * int(Jkl[m]) % P) % P for m in range(2)}
            return (pis.pop() if len(pis) == 1 else None), all(v == 0 for v in Y[2:])
        pi1 = {}; shape_ok = True
        for i in range(4):
            for j in range(i + 1, 4):
                p_, tr0 = read(out5(i, j), 3); pi1[(i, j)] = p_; shape_ok &= (p_ is not None) and tr0
        Y7, low = out7(); pi2, tr7 = read(Y7, 5)
        print("channel %d: first order: output proportional to J(k+l), no transverse part, for all six pairs: %s; values nonzero: %s"
              % (trial, shape_ok, all(v for v in pi1.values())), flush=True)
        print("   second order: Taylor coefficients below t^8 that are nonzero: %d; output proportional to J(k+l): %s; no transverse part: %s; nonzero: %s"
              % (low, pi2 is not None, tr7, bool(pi2)))
        if shape_ok and pi2 is not None:
            S = (pi1[(0, 1)] * pi1[(2, 3)] + pi1[(0, 2)] * pi1[(1, 3)] + pi1[(0, 3)] * pi1[(1, 2)]) % P
            r = pi2 * inv(S) % P if S else None
            small = [(n, d) for d in range(1, 41) for n in range(-80, 81) if r is not None and (n - r * d) % P == 0 and np.gcd(abs(n), d) == 1]
            print("   pi2 / (sum over pairings of pi1 pi1) modulo P = %s; as a fraction with denominator up to 40: %s;  Moyal value 3/5: %s"
                  % (r, small[:2], r == 3 * inv(5) % P))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
