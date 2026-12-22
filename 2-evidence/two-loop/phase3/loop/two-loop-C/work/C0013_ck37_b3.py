"""C13.1 (track C): bosonic smoothing of PROXIES for the most singular terms, R2 (eta^-3, two r) and b3 (eta^-4, three r),
on the normal line, reading (R), sampled.  The proxies keep the singular structure of CK (2.30)/Karlsson (C.1) and replace
the omega-bilinears by fixed random tensors X (so exact internal cancellations, if any, are not used: a conservative test).
  L^(p)_{a0b0,...,apbp} = antisymmetrisation over the p+1 pairs of (lb g lb)(lb g r1)...(lb g rp), r's bounded tangent fields.
  R2-proxy:  eta^-3 L^(2)_{ab,cd,ef} (l g^ef l) X^{abcd}      (CK: eta^-3 L^(2)_{ab,cd,ef}(l g^ef l)(l g^bcd w))
  b3-proxy:  eta^-4 L^(3)_{ab,cd,ef,gh} (l g^ab l)(l g^ce l) X^{dfgh}  (CK: ... (l g^dg_ijk l)(w g^fhijk w); the 5-form
             bilinear of l does not vanish at the Cartan locus, so X^{dfgh} keeps the scaling |t|^-5)
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import (S, AX, eta, two_form, flow, sample_f, lam, bar, projector, SF)


def psign(p):
    return SF.psign(list(p))


def forms(lb, rs):
    return [two_form(lb, lb) * S[:, None] * S[None, :]] + [two_form(lb, r) * S[:, None] * S[None, :] for r in rs]


def proxies(l, lb, rs, XR, Xb):
    """contract each term of the pair-antisymmetrisation directly (never build L^(p))."""
    e = eta(l, lb)
    Lg = two_form(l, l)
    F2 = forms(lb, rs[:2])
    R2 = sum(psign(p) * np.einsum('ab,cd,ef,ef,abcd->', F2[p[0]], F2[p[1]], F2[p[2]], Lg, XR, optimize=True)
             for p in itertools.permutations(range(3))) / e ** 3
    F3 = forms(lb, rs[:3])
    b3 = sum(psign(p) * np.einsum('ab,cd,ef,gh,ab,ce,dfgh->', F3[p[0]], F3[p[1]], F3[p[2]], F3[p[3]], Lg, Lg, Xb,
                                  optimize=True) for p in itertools.permutations(range(4))) / e ** 4
    return R2, b3


if __name__ == '__main__':
    t00 = time.time()
    N = int(_os.environ.get('NSAMP', '200')); eps = 0.3
    rng = np.random.default_rng(41)
    fs = [sample_f(rng) for _ in range(N)]
    r0s = [rng.normal(size=32) + 1j * rng.normal(size=32) for _ in range(3)]
    XR = rng.normal(size=(11,) * 4) + 1j * rng.normal(size=(11,) * 4)
    Xb = rng.normal(size=(11,) * 4) + 1j * rng.normal(size=(11,) * 4)
    res = []
    for t in (1.0, 1e-2, 1e-4, 1e-6):
        l0 = lam(t); lb0 = bar(l0)
        P0 = projector(lb0, l0)[0]
        u = proxies(l0, lb0, [P0.dot(r) for r in r0s], XR, Xb)
        vR, vb = [], []
        for f in fs:
            lp = flow(l0, bar(f), f, eps, 1.0); lbp = bar(lp)
            Pp = projector(lbp, f)[0]
            a, b = proxies(lp, lbp, [Pp.dot(r) for r in r0s], XR, Xb)
            vR.append(a); vb.append(b)
        vR, vb = np.array(vR), np.array(vb)
        r = dict(t=t, unsmoothed_R2=float(abs(u[0])), unsmoothed_b3=float(abs(u[1])),
                 smoothed_R2=float(abs(vR.mean())), smoothed_R2_se=float(np.std(vR) / np.sqrt(N)),
                 smoothed_b3=float(abs(vb.mean())), smoothed_b3_se=float(np.std(vb) / np.sqrt(N)),
                 max_abs_R2=float(np.max(abs(vR))), max_abs_b3=float(np.max(abs(vb))))
        res.append(r); print({k: (float('%.4g' % v) if isinstance(v, float) else v) for k, v in r.items()}, round(time.time() - t00, 1), flush=True)
    json.dump(dict(eps=eps, N=N, reading='R', results=res), open('C0013-ck37-b3.json', 'w'), indent=1)
