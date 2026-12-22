"""C9.2 (track C): termwise t-orders of the S-side of the E1 sub-sector (m = 5 skeleton with one external R1).

The theta-integral factor is replaced by a fixed generic functional u (t-independent), so each term is
sign * coef * det with the external D-vector contracted into u: this is the coefficient side ('S-side') of E1, which
multiplies a leg factor of order >= t^4 (C9.1(a): every leg, also D-acted, vanishes on the Cartan cone).
Reported: histogram of termwise orders, sigma-sum and pattern-sum orders, and the order of the total, per external vertex.
A termwise order <= -2 (normalized <= -9) would allow t^-5 in E1-type sectors (e.g. (m, n_Theta) = (5, 1) of Omega o Q^17).
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from flint import nmod_mat
import C0008_localized as L
from C0009_e1 import E1
from C0004_bghost import P

NPT = int(_os.environ.get('NPT', '56'))
SH = int(_os.environ.get('SH', '30'))
JXS = tuple(int(x) for x in _os.environ.get('JXS', '1,0').split(','))
AP = tuple(int(x) for x in _os.environ.get('APRIME', '1,2,3,4,5').split(','))


def main():
    t0 = time.time()
    st = E1(Aprime=AP)
    u = np.random.default_rng(4321).integers(0, P, 32)
    ts = list(range(2, 2 + NPT + 4))
    vals, meta = [], None
    for i, t in enumerate(ts):
        tot, n = st.omega(t, collect=True, ufix=u, jxs=JXS)
        vals.append([c['val'] for c in st.collected])
        if meta is None:
            meta = [(c['jx'], tuple(c['sig'])) for c in st.collected]
        else:
            assert len(st.collected) == len(meta)
        if i % 10 == 0:
            print('t', t, 'terms', n, round(time.time() - t0, 1), flush=True)
    Y = (np.array(vals, dtype=np.int64).T * np.array([pow(t, SH, P) for t in ts], dtype=np.int64)) % P   # (nterms, npts)
    Vm = nmod_mat([[pow(x, e, P) for e in range(NPT)] for x in ts[:NPT]], P).inv()
    Vi = np.array([[int(Vm[i, k]) for k in range(NPT)] for i in range(NPT)], dtype=np.int64)
    Cf = np.zeros((Y.shape[0], NPT), dtype=np.int64)
    for k in range(NPT):                                       # Cf[:, e] = sum_k Y[:, k] Vi[e, k]
        Cf = (Cf + np.outer(Y[:, k], Vi[:, k]) % P) % P
    ok = True
    for jj, x in enumerate(ts[NPT:]):
        pw = np.array([pow(x, e, P) for e in range(NPT)], dtype=np.int64)
        pred = np.zeros(Y.shape[0], dtype=np.int64)
        for e in range(NPT):
            pred = (pred + Cf[:, e] * pw[e]) % P
        if np.any((pred - Y[:, NPT + jj]) % P):
            ok = False
    def lowest(row):
        nz = np.nonzero(row % P)[0]
        return None if len(nz) == 0 else int(nz[0]) - SH
    ordT = [lowest(Cf[k]) for k in range(Cf.shape[0])]
    res = dict(prime=P, Aprime=list(AP), jxs=list(JXS), shift=SH, npts=NPT, fits_verified=ok, nterms=len(meta),
               term_order_hist=dict(Counter(str(o) for o in ordT)))
    # per external vertex totals, per pattern (24*5 sigma per pattern block of 120)
    for jx in JXS:
        idx = [k for k, m in enumerate(meta) if m[0] == jx]
        tot = Cf[idx].sum(axis=0) % P
        res['total_order_jx%d' % jx] = lowest(tot)
        npat = len(idx) // 120
        pords = [lowest(Cf[idx[120 * p:120 * (p + 1)]].sum(axis=0) % P) for p in range(npat)]
        res['pattern_sum_orders_jx%d' % jx] = dict(Counter(str(o) for o in pords))
        res['class_i_order_jx%d' % jx] = lowest(Cf[idx[:5 * 120]].sum(axis=0) % P)
        res['class_ii_order_jx%d' % jx] = lowest(Cf[idx[5 * 120:]].sum(axis=0) % P)
    alltot = Cf.sum(axis=0) % P
    res['total_order'] = lowest(alltot)
    res['seconds'] = round(time.time() - t0, 1)
    for k, v in res.items():
        print(k, v, flush=True)
    json.dump(res, open('C0009-e1orders%s.json' % L.H.SUF, 'w'), indent=1)


if __name__ == '__main__':
    main()
