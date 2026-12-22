"""C13.1 (track C): the BOSONIC part of CK's smoothing for the r^1 coefficient functions of R1 and of the first term of b1
(Karlsson 1412.5983 (C.1)), on the normal line, reading (R), sampled (floating point).
  R1^a  ~ eta^-2 L1_{ab,cd}(r) (l g^bcd)_alpha                    (one r, one D)
  b1    ~ eta^-2 L1_{ab,cd}(r) (l g^a)_alpha (l g^bcd)_beta       (one r, two D)
  L1_{ab,cd}(r) = (lb g_ab lb)(lb g_cd r) - (lb g_cd lb)(lb g_ab r).
The r-variable is carried along as a bounded tangent field: r' = P(lb', f) r0 for a fixed random r0 (the smoothing transports
r by the bounded Jacobian of the lbar-flow; the gbar-shift of r and the fermionic partners are not included here).
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import (G, C, CG, CG2, S, AX, eta, two_form, flow, sample_f, lam, bar, projector)

G3 = {}
for b, c, d in itertools.permutations(AX, 3):
    G3[(b, c, d)] = G[b].dot(G[c]).dot(G[d])


def L1(lb, r):
    A = two_form(lb, lb) * S[:, None] * S[None, :]
    Br = two_form(lb, r) * S[:, None] * S[None, :]
    return np.einsum('ab,cd->abcd', A, Br) - np.einsum('cd,ab->abcd', A, Br)


def lg3(l):
    out = np.zeros((11, 11, 11, 32), dtype=complex)
    lC = l.dot(C)
    for (b, c, d), M in G3.items():
        out[b, c, d] = lC.dot(M)
    return out


def coefs(l, lb, r, uR, ub):
    e2 = eta(l, lb) ** 2
    L = L1(lb, r)
    T3 = lg3(l)
    R1 = np.einsum('abcd,bcdx->ax', L, T3) / e2                     # [a, alpha]
    la = np.stack([l.dot(CG[a]) for a in AX], axis=0)                # (l g^a)_alpha
    b1 = np.einsum('abcd,ax,bcdy->xy', L, la, T3) / e2               # [alpha, beta]
    return np.sum(R1 * uR), np.sum(b1 * ub)


if __name__ == '__main__':
    t00 = time.time()
    N = int(_os.environ.get('NSAMP', '400')); eps = 0.3
    rng = np.random.default_rng(31)
    fs = [sample_f(rng) for _ in range(N)]
    r0 = rng.normal(size=32) + 1j * rng.normal(size=32)
    uR = rng.normal(size=(11, 32)) + 1j * rng.normal(size=(11, 32))
    ub = rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32))
    res = []
    for t in (1.0, 1e-2, 1e-4, 1e-6):
        l0 = lam(t); lb0 = bar(l0)
        rr = projector(lb0, l0)[0].dot(r0)                           # a tangent vector at lb0 (reference spinor l0)
        u0R, u0b = coefs(l0, lb0, rr, uR, ub)
        vR, vb = [], []
        for f in fs:
            lp = flow(l0, bar(f), f, eps, 1.0); lbp = bar(lp)
            rp = projector(lbp, f)[0].dot(r0)
            a, b = coefs(lp, lbp, rp, uR, ub)
            vR.append(a); vb.append(b)
        vR, vb = np.array(vR), np.array(vb)
        r = dict(t=t, unsmoothed_R1=float(abs(u0R)), unsmoothed_b1=float(abs(u0b)),
                 smoothed_R1=float(abs(vR.mean())), smoothed_R1_se=float(np.std(vR) / np.sqrt(N)),
                 smoothed_b1=float(abs(vb.mean())), smoothed_b1_se=float(np.std(vb) / np.sqrt(N)),
                 max_abs_R1=float(np.max(abs(vR))), max_abs_b1=float(np.max(abs(vb))))
        res.append(r)
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}, round(time.time() - t00, 1), flush=True)
    json.dump(dict(eps=eps, N=N, reading='R', results=res), open('C0013-ck37-r1.json', 'w'), indent=1)
