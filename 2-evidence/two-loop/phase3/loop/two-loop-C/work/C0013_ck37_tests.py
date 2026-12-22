"""C13.1 (track C), two further SAMPLED tests of the bosonic part of CK's smoothing (floating point).

(a) Reading (C) (literal i*eps): does eta(l', lb') vanish on a real-codimension-2 set of the auxiliary space at a generic,
    non-Cartan point (t = 1)?  Test: winding number of eta(l'(f(z)), lb'(f(z))) around small circles in a complex
    one-parameter family f(z) = exp(z X1) f0.  A nonzero winding number = a zero inside = a codim-2 zero set, on which
    b_k ~ eta^{-(k+1)} has poles of order k+1: not absolutely integrable for k >= 1.
    Control: the same in reading (R), where eta(l', conj-partner of l') = sum |.|^2 >= 0 cannot wind.
(b) Continuity at the Cartan point: the smoothed b0, R0 along two different normal lines through the same Cartan point
    e0: l(t) = e0 + t e7 and l(t) = U(e0 + t e7) with U in the stabiliser of e0.  Different limits as t -> 0 mean the
    smoothed coefficient is bounded but discontinuous at the Cartan locus (then its lambda-derivatives are unbounded).
    Common random numbers (same auxiliary samples) for both lines.
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm, null_space
from C0013_ck37_num import (G, G2, C, AX, eta, b0_coef, R0_coef, flow, sample_f, lam, bar, purity)


def winding(l0, lb0, f0, X1, z0, rad, eps, kappa, npts=64):
    vals = []
    for k in range(npts + 1):
        z = z0 + rad * np.exp(2j * np.pi * k / npts)
        f = expm(z * X1).dot(f0)
        fb = bar(f)
        lp = flow(l0, fb, f, eps, kappa, nstep=12)
        lbp = bar(lp) if kappa == 1.0 else flow(lb0, f, fb, eps, kappa, nstep=12)
        vals.append(eta(lp, lbp))
    ph = np.unwrap(np.angle(np.array(vals)))
    return int(round((ph[-1] - ph[0]) / (2 * np.pi))), float(np.min(np.abs(vals)))


def stabiliser_U(rng, l0, scale=0.6):
    gens = [G2[(a, b)] / 2 for a in AX for b in AX if a < b]
    M = np.stack([g.dot(l0) for g in gens], axis=1)          # 32 x 55
    ns = null_space(M)
    x = ns.dot(rng.normal(size=ns.shape[1]) + 1j * rng.normal(size=ns.shape[1]))
    X = sum(c * g for c, g in zip(x, gens))
    X = X / np.linalg.norm(X) * scale
    return expm(X)


if __name__ == '__main__':
    t00 = time.time()
    out = {}
    eps = 0.3
    rng = np.random.default_rng(7)
    # (a) winding numbers at t = 1 over a grid of small circles in the z-plane
    l0 = lam(1.0); lb0 = bar(l0)
    found = []
    for trial in range(int(_os.environ.get('NTRIAL', '6'))):
        f0 = sample_f(rng)
        X1 = sum((rng.normal() + 1j * rng.normal()) * G2[(a, b)] / 4 for (a, b) in G2 if a < b)
        X1 = X1 / np.linalg.norm(X1) * 2.0
        for kappa, name in ((1j, 'C'), (1.0, 'R')):
            w, mn = winding(l0, lb0, f0, X1, 0.0, 1.0, eps, kappa)
            found.append(dict(trial=trial, reading=name, winding_unit_circle=w, min_abs_eta_on_circle=mn))
            print(found[-1], round(time.time() - t00, 1), flush=True)
    out['winding'] = found
    # (b) two normal lines through the Cartan point e0
    N = int(_os.environ.get('NSAMP', '600'))
    fs = [sample_f(rng) for _ in range(N)]
    ub = rng.normal(size=(11, 32)) + 1j * rng.normal(size=(11, 32))
    uR = rng.normal(size=(11, 11)) + 1j * rng.normal(size=(11, 11))
    e0 = lam(0.0)
    U = stabiliser_U(rng, e0)
    lines = {'e7': lambda t: lam(t), 'Ue7': lambda t: U.dot(lam(t))}
    res = []
    for name, L in lines.items():
        for t in (1e-3, 1e-5):
            l = L(t); lb = bar(l)
            vb = np.array([np.sum(b0_coef(lp, bar(lp)) * ub) for lp in (flow(l, bar(f), f, eps, 1.0) for f in fs)])
            vR = np.array([np.sum(R0_coef(lp, bar(lp)) * uR) for lp in (flow(l, bar(f), f, eps, 1.0) for f in fs)])
            r = dict(line=name, t=t, purity=float(purity(l)), b0_mean=[float(vb.mean().real), float(vb.mean().imag)],
                     b0_se=float(np.std(vb) / np.sqrt(N)), R0_mean=[float(vR.mean().real), float(vR.mean().imag)],
                     R0_se=float(np.std(vR) / np.sqrt(N)),
                     b0_median_abs_diff_vs_first=None)
            res.append((name, t, vb, vR, r))
            print({k: v for k, v in r.items() if k != 'b0_median_abs_diff_vs_first'}, round(time.time() - t00, 1), flush=True)
    # paired differences (common random numbers): same line, t=1e-3 vs 1e-5 ; different lines at t=1e-5
    d = {}
    vb_e7_5 = res[1][2]; vb_U_5 = res[3][2]; vb_e7_3 = res[0][2]
    vR_e7_5 = res[1][3]; vR_U_5 = res[3][3]; vR_e7_3 = res[0][3]
    for nm, a, b in (('b0 e7: t=1e-3 vs 1e-5', vb_e7_3, vb_e7_5), ('b0 at t=1e-5: e7 vs Ue7', vb_e7_5, vb_U_5),
                     ('R0 e7: t=1e-3 vs 1e-5', vR_e7_3, vR_e7_5), ('R0 at t=1e-5: e7 vs Ue7', vR_e7_5, vR_U_5)):
        diff = a - b
        d[nm] = dict(mean_abs=float(abs(diff.mean())), se=float(np.std(diff) / np.sqrt(N)),
                     frac_samples_changed=float(np.mean(np.abs(diff) > 1e-6 * (np.abs(a) + 1e-12))))
        print(nm, d[nm], flush=True)
    out['continuity'] = [r for (_, _, _, _, r) in res]
    out['paired_differences'] = d
    # (c) the apex: l = s (e0 + 0.5 e7), s -> 0 (b0 is homogeneous of degree -1 in lambda, R0 of degree -2)
    apex = []
    for sc in (1.0, 1e-2, 1e-4):
        l = sc * lam(0.5)
        vb = np.array([np.sum(b0_coef(lp, bar(lp)) * ub) for lp in (flow(l, bar(f), f, eps, 1.0) for f in fs)])
        vR = np.array([np.sum(R0_coef(lp, bar(lp)) * uR) for lp in (flow(l, bar(f), f, eps, 1.0) for f in fs)])
        r = dict(scale=sc, unsmoothed_b0=float(abs(np.sum(b0_coef(l, bar(l)) * ub))), unsmoothed_R0=float(abs(np.sum(R0_coef(l, bar(l)) * uR))),
                 smoothed_b0=float(abs(vb.mean())), smoothed_b0_se=float(np.std(vb) / np.sqrt(N)),
                 smoothed_R0=float(abs(vR.mean())), smoothed_R0_se=float(np.std(vR) / np.sqrt(N)))
        apex.append(r); print('apex', r, round(time.time() - t00, 1), flush=True)
    out['apex'] = apex
    json.dump(out, open('C0013-ck37-tests.json', 'w'), indent=1)
