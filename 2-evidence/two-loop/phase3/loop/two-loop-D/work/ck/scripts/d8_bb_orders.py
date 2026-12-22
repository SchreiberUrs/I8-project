"""Track D, INSTR-D-0008 (D8.2 iv): t-pole orders of (b^2)_1, (b^3)_1 (and, as calibration, of b0, b1) for CK's b on C's
normal line lambda(t) = e0 + t e7, lbar = e31 + e24 (eta = 32 t; C0004_poles.LinePoint), random r in R_lbar, random k.
  (b^2)_1 = {b0, b1} = r W.D,  W = 2 A_a g V + (u.d_lambda) V   (C0005_bb; A_a the antisymmetric part of b1's DD matrix,
            u b1's N-vector, g = {D,D} = -(C G^e) k_e, V the D-vector of b0)
  (b^3)_1 = b0 (b^2)_1 = (V.D)(r W.D):  antisymmetric DD part V^[X W^Y] and the scalar part 1/2 (V g W).
Each quantity f(t) is a rational function with denominator a power of eta = 32 t; t^m f(t) is interpolated exactly mod P
(Lagrange on NPT values, verified on 4 further values) and its order at t = 0 minus m is the t-order (negative = pole).
Run from a copy of C's work directory (engine unchanged): python3 -B d8_bb_orders.py [seed ...]"""
import os, sys, json, time
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK
from C0004_poles import LinePoint
from C0005_bb import b0_vec_at

SH, NPT, NCHK = 8, 26, 4
TS = list(range(1, NPT + NCHK + 1))


def objects(t, seed):
    pt = LinePoint(t, seed)
    N, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
    V = N * inv(eta) % P
    g = (-pt.CGk) % P
    K_ = c_term(pt, CK.b1_piece, 1, [0])
    A, u = CK.b1_ops(pt, K_)
    Aa = (A - A.T) * inv(2) % P
    Nu, _ = b0_vec_at(u, pt.Ml, pt.k)
    deta = 2 * int(np.sum(bil(pt.lam, u, 2) * pt.Ml) % P) % P
    ie = inv(eta)
    dV = (Nu * ie - deta * ie % P * ie % P * N) % P
    W = (2 * Aa.dot(g.dot(V) % P) + dV) % P
    VW = (np.outer(V, W) - np.outer(W, V)) % P            # antisymmetric part of V^X W^Y (times 2)
    VgW = int(V.dot(g).dot(W) % P)
    kappaW = int(pt.lam.dot(g).dot(W) % P)                  # (g lambda).W  -> must vanish (q-closedness of W.D)
    kappaV = int(pt.lam.dot(g).dot(V) % P)                  # (g lambda).V  -> box (item (i))
    ksq = int(sum(int(pt.k[a]) * int(pt.kup[a]) for a in AX) % P)
    return dict(V=V, A=Aa, u=u, W=W, VW=VW.reshape(-1), VgW=np.array([VgW]), kappaW=kappaW, kappaV=kappaV, ksq=ksq)


def lag_coeffs(xs, ys):
    """coefficients (low to high) of the interpolating polynomial mod P (Newton form -> monomial)"""
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * inv(xs[i] - xs[i - j]) % P
    poly = [0] * n
    for i in range(n - 1, -1, -1):
        # poly = poly * (x - xs[i]) + coef[i]
        new = [0] * n
        for d in range(n - 1):
            new[d + 1] = (new[d + 1] + poly[d]) % P
            new[d] = (new[d] - xs[i] * poly[d]) % P
        new[0] = (new[0] + coef[i]) % P
        poly = new
    return poly


def peval(poly, x):
    v = 0
    for c in reversed(poly):
        v = (v * x + c) % P
    return v


def order(vals_by_t, ncomp):
    """t-order of a vector-valued rational function: min over components of ord_0(t^SH f) - SH; also fit check."""
    best, ok = None, True
    for c in range(ncomp):
        ys = [int(vals_by_t[t][c]) * pow(t, SH, P) % P for t in TS]
        if not any(ys):
            continue
        poly = lag_coeffs(TS[:NPT], ys[:NPT])
        if any(peval(poly, t) != y for t, y in zip(TS[NPT:], ys[NPT:])):
            ok = False
            continue
        nz = next((e for e, x in enumerate(poly) if x), None)
        if nz is not None:
            best = nz - SH if best is None else min(best, nz - SH)
    return best, ok


if __name__ == '__main__':
    seeds = [int(a) for a in sys.argv[1:]] or [11, 12]
    out = {'prime': P, 'line': 'lambda(t) = e0 + t e7, lbar = e31 + e24 (C0004_poles.LinePoint)', 'shift': SH, 'npts': NPT, 'nchk': NCHK}
    for s in seeds:
        t0 = time.time()
        obs = {t: objects(t, s) for t in TS}
        res = {}
        for name in ('V', 'A', 'u', 'W', 'VW', 'VgW'):
            arr = {t: np.asarray(obs[t][name]).reshape(-1) % P for t in TS}
            o, ok = order(arr, len(arr[TS[0]]))
            res[name] = dict(t_order=o, fit_ok=ok)
        res['kappaW_zero_all_t'] = all(obs[t]['kappaW'] == 0 for t in TS)
        res['kappaV_equals_c_ksq'] = len({obs[t]['kappaV'] * inv(obs[t]['ksq']) % P for t in TS}) == 1 if obs[TS[0]]['ksq'] else None
        res['kappaV_over_ksq'] = rat(obs[TS[0]]['kappaV'] * inv(obs[TS[0]]['ksq']) % P) if obs[TS[0]]['ksq'] else None
        res['seconds'] = round(time.time() - t0, 1)
        out[s] = res
        print(s, json.dumps(res), flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_bb_orders.json'), 'w'), indent=1)
