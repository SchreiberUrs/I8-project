"""Track D, D8.1/D8.2 add-on: t-pole order of delta2 (the r^2 part of b - b^dagger, d8_div2) on C's normal line
lambda(t) = e0 + t e7, lbar = e31 + e24 (C0004_poles.LinePoint, r-slots 0, 1 random in R_lbar, seed 11).
For each t a fresh lift (S, I) is chosen (the divergence is lift-independent, checked in d8_div2); t^SH delta2(t) is
interpolated exactly on NPT values and verified on NCHK more.  python3 -B d8_div2_orders.py [seed]"""
import os, sys, json, time
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
from C0004_poles import LinePoint
import d8_div2 as DV
import d8_bb_orders as BO

SH, NPT, NCHK = 10, int(os.environ.get('NPT', '30')), 4

if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    TS = list(range(1, NPT + NCHK + 1))
    vals = {}
    t0 = time.time()
    for t in TS:
        pt = LinePoint(t, seed)
        w = pt.w % P
        S = DV.choose_S(w, DV.PAIRS); I = DV.choose_I(np.stack([w[i, j] for (i, j) in S], axis=1), list(range(32)))
        d2, ok = DV.cone_div(DV.field_b2, pt.lam, pt.lb, pt.sl[:2], pt.k, 3, 6, S, I)
        assert ok
        vals[t] = d2 % P
        print(t, int(np.count_nonzero(d2)), round(time.time() - t0, 1), flush=True)
    BO.SH, BO.NPT, BO.NCHK, BO.TS = SH, NPT, NCHK, TS
    o, okfit = BO.order(vals, 32)
    out = dict(prime=P, seed=seed, line='lambda(t)=e0+t e7, lbar=e31+e24', shift=SH, npts=NPT, nchk=NCHK,
               delta2_t_order=o, fit_ok=okfit, seconds=round(time.time() - t0, 1))
    print(out, flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_div2_orders.json'), 'w'), indent=1)
