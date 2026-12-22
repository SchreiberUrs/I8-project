"""Track D, INSTR-D-0008 (D8.1): b - b^dagger for CK's b (1212.5175 eq. 2.30), order r^1, with respect to the
unregulated measure.  Following the instruction, b - b^dagger is the set of terms in which the lambda-derivative of an
N-operator acts on the coefficient functions:  for an operator c_ij N^ij (N^ij = (lambda g^ij d_lambda), divergence-free
for the Lorentz-invariant [d lambda]),  (c N)^dagger = -c N - (N c),  so the N-part of b differs from (minus) its
adjoint by the scalar  delta = sum_ij N^ij(c_ij).
At r^1, C's engine (C0004_ckb.b1_ops) writes b1 = r (A^{XY} D_X D_Y + v.d_lambda) with
  v_Z = -1/3 sum_ijk K_ijk [ w^ij_Z k^k + w^jk_Z k^i + w^ki_Z k^j ],  w^ij = g^ij lambda,  K = eta^-2 L1 . (X1 + 2/7 X2).
So c_ij = -1/3 (K_ijk + K_kij + K_jki) k^k  (k raised), and delta_1 = r sum_{i,j} d/dtau c_ij(lambda + tau w^ij) at tau = 0.
The derivative is exact: c_ij(tau) = N(tau)/eta(tau)^2 with N quadratic and eta quadratic in tau (values at tau = 0..3).
Run (from a copy of C's work directory, C's engine unchanged):  python3 -B d8_bdagger.py [seeds]   (P20 env: prime)"""
import os, sys, json, itertools, time
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *            # P, bil, lowered, ein, inv, SF, G, C, ETA, AX, Point, c_term, rat
from C0005_bcheck import XPoint
import C0004_ckb as CK


def cmat(pt, slot=0):
    """c_ij (11x11, lower indices) of the N-part of b1 at the point (r-slot 'slot'), eta^-2 included."""
    K = c_term(pt, CK.b1_piece, 1, [slot])                    # K_ijk, lower
    kup = pt.kup
    c = np.zeros((11, 11), dtype=np.int64)
    Kk1 = np.tensordot(K, kup, axes=([2], [0])) % P           # K_ijk k^k
    Kk2 = np.tensordot(K, kup, axes=([0], [0])) % P           # K_kij k^k -> indices (i,j)
    Kk3 = np.tensordot(K, kup, axes=([1], [0])) % P           # K_jki k^k -> indices (k? ) : K_{j k i} k^k -> (j,i)
    c = (Kk1 + Kk2 + Kk3.T) % P
    return (-inv(3)) * c % P


def vfield(pt, slot=0):
    """v from C's b1_ops (for the consistency check v = sum c_ij w^ij)."""
    K = c_term(pt, CK.b1_piece, 1, [slot])
    A, v = CK.b1_ops(pt, K)
    return v


def lag_eval(xs, ys, x):
    tot = 0
    for a, (xa, ya) in enumerate(zip(xs, ys)):
        num, den = 1, 1
        for b, xb in enumerate(xs):
            if b != a:
                num = num * (x - xb) % P; den = den * (xa - xb) % P
        tot = (tot + ya * num % P * inv(den)) % P
    return tot


def lag_deriv0(xs, ys):
    """derivative at 0 of the Lagrange polynomial through (xs, ys)"""
    tot = 0
    for a, (xa, ya) in enumerate(zip(xs, ys)):
        den = 1
        for b, xb in enumerate(xs):
            if b != a:
                den = den * (xa - xb) % P
        # d/dx prod_{b != a} (x - xb) at 0 = sum_c prod_{b != a, c} (0 - xb)
        dsum = 0
        others = [xb for b, xb in enumerate(xs) if b != a]
        for c in range(len(others)):
            pr = 1
            for d, xd in enumerate(others):
                if d != c:
                    pr = pr * (-xd) % P
            dsum = (dsum + pr) % P
        tot = (tot + ya * dsum % P * inv(den)) % P
    return tot


def delta1(lam, lb, slots, k, slot=0):
    pt0 = XPoint(lam, lb, slots, k)
    w = pt0.w                                                # (11,11,32): w^ij = g^ij lambda (upper ij)
    # lower-index c pairs with upper-index w: N^ij c_ij with c_ij lower and w^ij upper
    tot = 0
    eta0 = pt0.eta
    for i in AX:
        for j in AX:
            if i == j:
                continue
            wij = w[i, j] % P
            if not np.any(wij):
                continue
            taus, vals, etas = [], [], []
            for tau in range(8):
                pt = XPoint((lam + tau * wij) % P, lb, slots, k)
                etas.append(pt.eta)
                if pt.eta == 0:
                    continue
                cij = int(cmat(pt, slot)[i, j])
                taus.append(tau); vals.append(cij * pt.eta % P * pt.eta % P)   # N(tau) = c eta^2, quadratic in tau
                if len(taus) == 4:
                    break
            assert taus[0] == 0 and len(taus) == 4
            dN = lag_deriv0(taus[:3], vals[:3])
            if lag_eval(taus[:3], vals[:3], taus[3]) != vals[3]:
                raise RuntimeError('numerator not quadratic at pair %s' % ((i, j),))
            de = lag_deriv0([0, 1, 2], etas[:3])
            if lag_eval([0, 1, 2], etas[:3], 3) != etas[3]:
                raise RuntimeError('eta not quadratic')
            f0, e0 = vals[0], etas[0]
            ie = inv(e0)
            dc = (dN * ie % P * ie - 2 * f0 * de % P * ie % P * ie % P * ie) % P
            tot = (tot + dc) % P
    return tot


if __name__ == '__main__':
    seeds = [int(a) for a in sys.argv[1:]] or [1, 2, 3]
    out = {'prime': P}
    for s in seeds:
        pt = Point(s)
        # consistency of the c_ij extraction with C's N-vector
        c = cmat(pt)
        v_from_c = np.tensordot(np.tensordot(c, ETA, axes=([0], [0])), ETA, axes=([0], [0]))   # raise? (c lower) -> pair with w upper
        v_c = sum(int(c[i, j]) * pt.w[i, j] for i in AX for j in AX if i != j) % P
        v_C = vfield(pt)
        t0 = time.time()
        d = delta1(pt.lam, pt.lb, pt.sl, pt.k)
        out[s] = dict(v_from_cij_equals_C_vfield=bool(not np.any((v_c - v_C) % P)), delta1=int(d), delta1_zero=(int(d) == 0),
                      seconds=round(time.time() - t0, 1))
        print(s, out[s], flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_bdagger.json'), 'w'), indent=1)
