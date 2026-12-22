"""Track D, D8.1 control 2: the delta_1 machinery with modified coefficient functions whose divergence is known to be
nonzero: c'_ij = c_ij (a.lambda) (a random), for which delta' = (a.lambda) delta + a.v with v = sum c_ij w^ij (C's N-vector),
and c''_ij = c_ij * eta, delta'' = eta delta + v(eta).  The same tau-sampling and Lagrange derivative as d8_bdagger.delta1,
with the numerator degree raised (3 resp. 4), and the predicted values computed independently from v.
python3 -B d8_bdagger_ctrl2.py [seed]"""
import os, sys, json, time
sys.path.insert(0, os.getcwd())
import numpy as np
import d8_bdagger as DB
from d8_bdagger import *


def delta_gen(lam, lb, slots, k, fmul, deg):
    pt0 = XPoint(lam, lb, slots, k)
    w = pt0.w
    tot = 0
    for i in AX:
        for j in AX:
            if i == j or not np.any(w[i, j] % P):
                continue
            wij = w[i, j] % P
            taus, vals, etas = [], [], []
            for tau in range(16):
                pt = XPoint((lam + tau * wij) % P, lb, slots, k)
                if pt.eta == 0:
                    continue
                c = int(cmat(pt)[i, j]) * fmul(pt) % P
                taus.append(tau); vals.append(c * pt.eta % P * pt.eta % P); etas.append(pt.eta)
                if len(taus) == deg + 2:
                    break
            assert taus[0] == 0
            if lag_eval(taus[:deg + 1], vals[:deg + 1], taus[deg + 1]) != vals[deg + 1]:
                raise RuntimeError('numerator degree > %d' % deg)
            dN = lag_deriv0(taus[:deg + 1], vals[:deg + 1])
            de = lag_deriv0(taus[:3], etas[:3])
            f0, e0 = vals[0], etas[0]; ie = inv(e0)
            tot = (tot + dN * ie % P * ie - 2 * f0 * de % P * ie % P * ie % P * ie) % P
    return tot


if __name__ == '__main__':
    s = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    pt = Point(s)
    a = np.random.default_rng(777).integers(0, P, 32)
    v = sum(int(cmat(pt)[i, j]) * pt.w[i, j] for i in AX for j in AX if i != j) % P
    out = {'prime': P, 'seed': s}
    t0 = time.time()
    d1 = delta_gen(pt.lam, pt.lb, pt.sl, pt.k, lambda p: int(np.dot(a.astype(object), p.lam.astype(object)) % P), 3)
    pred1 = int(np.dot(a.astype(object), v.astype(object)) % P)         # (a.lambda) * delta(=0) + a.v
    out['c_times_a_lambda'] = dict(delta=int(d1), predicted_a_dot_v=pred1, match=(int(d1) == pred1), nonzero=bool(d1),
                                   seconds=round(time.time() - t0, 1))
    print(out['c_times_a_lambda'], flush=True)
    t0 = time.time()
    d2 = delta_gen(pt.lam, pt.lb, pt.sl, pt.k, lambda p: p.eta, 4)
    Ml = pt.Ml
    veta = 2 * int(np.sum(bil(pt.lam, v, 2) * Ml) % P) % P                   # v(eta), as in C0005_bb (deta)
    out['c_times_eta'] = dict(delta=int(d2), predicted_v_eta=veta, match=(int(d2) == veta), nonzero=bool(d2),
                              seconds=round(time.time() - t0, 1))
    print(out['c_times_eta'], flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_bdagger_ctrl2.json'), 'w'), indent=1)
