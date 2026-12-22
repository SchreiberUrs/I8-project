"""Track D, D8.2 (iv) with C's contour partner: same quantities as d8_bb_orders.py, on lambda(t) = e0 + t e7 with
lbar = lbar(s) = e31 + s e24 (C0011_contour's partner; s = 1 is C0004_poles.LinePoint), at fixed generic s.
python3 -B d8_bb_orders_s.py s seed [seed ...]"""
import os, sys, json, time
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
import C0004_poles as CP
from C0004_poles import LinePoint
import d8_bb_orders as BO

KM = CP.K


class LinePointS(LinePoint):
    def __init__(self, t, seed=11, nslots=3, s=1):
        rng = np.random.default_rng(seed)
        lam = (KM.unit(0) + t * KM.unit(7)) % P
        lb = (KM.unit(31) + s * KM.unit(24)) % P
        self.lam, self.lb = lam, lb
        rb = KM.r_basis(lb)
        self.sl = [sum(int(rng.integers(-3, 4)) * v for v in rb) % P for _ in range(nslots)]
        self.k = rng.integers(-3, 4, 11) % P
        self.Mu = bil(lb, lb, 2); self.Ml = lowered(self.Mu, (0, 1))
        self.Pl = [lowered(bil(lb, x, 2), (0, 1)) for x in self.sl]
        self.Bl = {(i, j): lowered(bil(self.sl[i], self.sl[j], 2), (0, 1)) for i in range(nslots) for j in range(nslots)}
        self.Ll = bil(lam, lam, 2)
        self.eta = int(np.sum(self.Ll * self.Ml) % P)
        self.ok = self.eta != 0
        if not self.ok:
            return
        self.ie = inv(self.eta)
        self.phi = [int(np.sum(self.Ll * p) % P) for p in self.Pl]
        self.V5 = bil(lam, lam, 5)
        self.x = CP.formvecs(lam, 1); self.y = CP.formvecs(lam, 3); self.w = CP.formvecs(lam, 2)
        self.wl = lowered(self.w, (0, 1))
        self.LU2 = np.array([[SF.LU((i, j)).T % P if i != j else np.zeros((32, 32), dtype=np.int64) for j in AX] for i in AX])
        lC = lam.dot(C) % P
        self.ke = sum(int(self.k[e]) * (lC.dot(G[e]) % P) for e in AX) % P
        self.kup = (ETA * self.k) % P
        self.CGk = sum(int(self.k[e]) * (C.dot(G[e]) % P) for e in AX) % P


if __name__ == '__main__':
    S = int(sys.argv[1]); seeds = [int(a) for a in sys.argv[2:]] or [11]
    BO.LinePoint = lambda t, seed: LinePointS(t, seed, s=S)
    out = {'prime': P, 'line': 'lambda(t) = e0 + t e7, lbar(s) = e31 + s e24, s = %d' % S}
    for sd in seeds:
        t0 = time.time()
        obs = {t: BO.objects(t, sd) for t in BO.TS}
        res = {'eta_over_t': rat(obs and LinePointS(1, sd, s=S).eta)}
        for name in ('V', 'A', 'u', 'W', 'VW', 'VgW'):
            arr = {t: np.asarray(obs[t][name]).reshape(-1) % P for t in BO.TS}
            o, ok = BO.order(arr, len(arr[BO.TS[0]]))
            res[name] = dict(t_order=o, fit_ok=ok)
        res['kappaW_zero_all_t'] = all(obs[t]['kappaW'] == 0 for t in BO.TS)
        res['kappaV_over_ksq'] = sorted({rat(obs[t]['kappaV'] * inv(obs[t]['ksq']) % P) for t in BO.TS}) if obs[BO.TS[0]]['ksq'] else None
        res['seconds'] = round(time.time() - t0, 1)
        out[sd] = res
        print(sd, json.dumps(res), flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_bb_orders_s%d.json' % S), 'w'), indent=1)
