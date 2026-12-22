"""C9.1(a) (track C): where does S(t) ~ t^-1 come from?  Per-term, per-sigma-sum and per-pattern Laurent orders of the
localized channel S(t) (C0008_localized, default fixture: generic lbar seed 424242, A = {0,1,2,3}, Lambda at V0).

Each term (pattern, sigma) is  sign * coef(t) * det(t),  coef = product of loop R0 factors.  We evaluate every term at
NPT t-points, multiply by t^SH, interpolate (one Vandermonde inverse for all terms), verify at extra points, and report
the lowest t-power of: each term, its det factor, its coef factor, each sigma-sum (fixed pattern), each pattern class.
Also the t-orders of the building blocks: eta, L = lambda g_ab lambda, eta^-1 L, b0 D-vectors, R1 columns w, loop R0,
U columns (rank of U(0)).
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0004_bghost import P, bil, lowered

SH = int(_os.environ.get('SH', '25'))
NPT = int(_os.environ.get('NPT', '96'))
NCHK = 6


def lowest(coeffs):
    return next((e for e, c in enumerate(coeffs) if c % P), None)


def fit_many(Y, ts):
    """Y: (nterms, NPT+NCHK) values of t^SH * term; returns coefficient arrays (nterms, NPT) and ok flags."""
    xs = ts[:NPT]
    V = nmod_mat([[pow(x, e, P) for e in range(NPT)] for x in xs], P)
    Vi = V.inv()
    Vi = np.array([[int(Vi[i, k]) for k in range(NPT)] for i in range(NPT)], dtype=object)
    Cf = (Y[:, :NPT].astype(object).dot(Vi.T)) % P
    ok = []
    for k in range(Y.shape[0]):
        good = True
        for jj, x in enumerate(ts[NPT:]):
            v = sum(int(Cf[k, e]) * pow(x, e, P) for e in range(NPT)) % P
            if v != int(Y[k, NPT + jj]) % P:
                good = False
                break
        ok.append(good)
    return Cf, ok


def main():
    t0 = time.time()
    st = L.Setup()
    ts = list(range(2, 2 + NPT + NCHK))
    terms, dets, coefs = [], [], []
    meta = None
    for i, t in enumerate(ts):
        tot, n = st.S(t, collect=True)
        tv = [(c['sign'] * c['coef'] % P) * c['det'] % P for c in st.collected]
        assert sum(tv) % P == tot % P
        terms.append(tv)
        dets.append([c['det'] for c in st.collected])
        coefs.append([c['coef'] for c in st.collected])
        if meta is None:
            meta = [dict(pattern=k // 24, sigma=list(c['sigma']), pair=c['pair'] is not None) for k, c in enumerate(st.collected)]
        if i % 12 == 0:
            print('t', t, 'terms', n, round(time.time() - t0, 1), flush=True)
    T = np.array(terms, dtype=np.int64).T             # (nterms, npts)
    D = np.array(dets, dtype=np.int64).T
    Cc = np.array(coefs, dtype=np.int64).T
    sc = np.array([pow(t, SH, P) for t in ts], dtype=object)
    Y = (T.astype(object) * sc) % P
    YD = (D.astype(object) * sc) % P
    YC = (Cc.astype(object) * sc) % P
    CfT, okT = fit_many(Y, ts)
    CfD, okD = fit_many(YD, ts)
    CfC, okC = fit_many(YC, ts)
    print('fits verified: terms', all(okT), 'dets', all(okD), 'coefs', all(okC), round(time.time() - t0, 1), flush=True)
    ordT = [None if lowest(list(CfT[k])) is None else lowest(list(CfT[k])) - SH for k in range(len(meta))]
    ordD = [None if lowest(list(CfD[k])) is None else lowest(list(CfD[k])) - SH for k in range(len(meta))]
    ordC = [None if lowest(list(CfC[k])) is None else lowest(list(CfC[k])) - SH for k in range(len(meta))]
    # sigma-sums per pattern, and pattern classes
    npat = len(meta) // 24
    pat_sum = [(CfT[24 * p:24 * (p + 1)].sum(axis=0)) % P for p in range(npat)]
    ordP = [None if lowest(list(s)) is None else lowest(list(s)) - SH for s in pat_sum]
    cls_i = (sum(pat_sum[:5]) % P) if npat >= 5 else None
    cls_ii = (sum(pat_sum[5:]) % P)
    tot = (cls_i + cls_ii) % P
    from collections import Counter
    res = dict(prime=P, shift=SH, npts=NPT,
               fits_verified=dict(terms=all(okT), dets=all(okD), coefs=all(okC)),
               term_order_hist=dict(Counter(str(o) for o in ordT)),
               det_order_hist=dict(Counter(str(o) for o in ordD)),
               coef_order_hist=dict(Counter(str(o) for o in ordC)),
               pattern_sigma_sum_orders=[str(o) for o in ordP],
               class_i_order=None if lowest(list(cls_i)) is None else lowest(list(cls_i)) - SH,
               class_ii_order=None if lowest(list(cls_ii)) is None else lowest(list(cls_ii)) - SH,
               total_order=None if lowest(list(tot)) is None else lowest(list(tot)) - SH,
               min_term_order=min(o for o in ordT if o is not None))
    for k, v in res.items():
        print(k, v, flush=True)
    res['seconds'] = round(time.time() - t0, 1)
    json.dump(res, open('C0009-sorders%s.json' % L.H.SUF, 'w'), indent=1)


if __name__ == '__main__':
    main()
