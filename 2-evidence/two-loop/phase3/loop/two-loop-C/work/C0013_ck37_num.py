"""C13.1 (track C), numerical part: the BOSONIC part of CK's smoothing (1212.5175 (3.2)/(3.7)) of the r^0 operators
b0 and R0, on our normal line lambda(t) = e0 + t e7, lambdabar = -C conj(lambda) = e31 + tbar e24, as t -> 0 at fixed eps.

SAMPLED, floating point (complex128). Not exact.

* Projector (3.4), verified exactly in C0013_ck37.py: P = 1 - Pi, Pi the projector onto span{g_a fb} along the tangent
  space T_l = ker(v -> (l g^b v)).  Since (3.4) is verified to be exactly that projector, P is computed here from the two
  subspaces (SVD bases): P depends only on span{g_a fb} and on the row space of (l g^b), which keeps it well conditioned
  near the Cartan locus, where the row space of (l g^b) degenerates (rank 9 -> 6).
* Translation: the flow of the vector field kappa*eps*f.W, d l/dtau = kappa*eps*P(l, fb) f, tau in [0,1] (RK4), and the
  barred flow d lb/dtau = kappa*eps*Pbar(lb, f) fb.  Reading (R): kappa = 1 (real translation; lb' = -C conj(l')).
  Reading (C): kappa = i (CK's i*eps taken literally with omega = d/dlambda): l' and lb' are not conjugate.
* f: pure spinors f = rho * U (e0 + c e7)/|.|, U = exp(sum x_ab G^a G^b / 4), x, c complex Gaussian, rho Rayleigh;
  fb = -C conj f.  Radial law |f|^2 ~ Gamma(23), as for exp(-|f|^2) on the 23-dim cone; the angular density is a
  smooth positive density on an open part of the cone (not the exact one; for boundedness only local integrability matters).
* Observables (coefficient functions, contracted with fixed random tensors):
  b0:  (1/2) eta^-1 (lb g_ab lb)(l g^ab g^i)_alpha ;  R0: eta^-1 (lb g^ab lb);  eta = (l g^ab l)(lb g_ab lb).
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
import C0003_superfields as SF

C = SF.C.astype(complex); G = [g.astype(complex) for g in SF.G]; S = np.array(SF.S, dtype=float); AX = range(11)
CG = [C.dot(g) for g in G]
G2 = {(a, b): G[a].dot(G[b]) for a in AX for b in AX if a != b}
CG2 = {k: C.dot(v) for k, v in G2.items()}


def two_form(x, y):
    T = np.zeros((11, 11), dtype=complex)
    for (a, b), M in CG2.items():
        T[a, b] = x.dot(M).dot(y)
    return T


def eta(l, lb):
    return np.einsum('ab,ab,a,b->', two_form(l, l), two_form(lb, lb), S, S)


def b0_coef(l, lb):
    """(1/2) eta^-1 (lb g_ab lb)(l g^ab g^i)_alpha, as an (11, 32) array."""
    M = two_form(lb, lb) * S[:, None] * S[None, :]
    out = np.zeros((11, 32), dtype=complex)
    for (a, b), Mab in CG2.items():
        v = l.dot(Mab)                       # (l g^ab)_beta as covector: l^T C G^a G^b
        for i in AX:
            out[i] += M[a, b] * v.dot(G[i])
    return 0.5 * out / eta(l, lb)


def R0_coef(l, lb):
    return two_form(lb, lb) / eta(l, lb)


def projector(l, fb):
    A = np.stack([G[a].dot(fb) for a in AX], axis=1)              # 32 x 11, columns g_a fb
    B = np.stack([l.dot(CG[b]) for b in AX], axis=0)              # 11 x 32, rows (l g^b)
    Ua, sa, _ = np.linalg.svd(A, full_matrices=False)
    _, sb, Vb = np.linalg.svd(B, full_matrices=False)
    Ap = Ua[:, :9]
    Bp = Vb[:9, :]
    Pi = Ap.dot(np.linalg.solve(Bp.dot(Ap), Bp))
    return np.eye(32) - Pi, sa, sb


def flow(l0, fb, f, eps, kappa, nstep=24):
    l = l0.copy()
    h = 1.0 / nstep
    F = lambda x: kappa * eps * projector(x, fb)[0].dot(f)
    for _ in range(nstep):
        k1 = F(l); k2 = F(l + 0.5 * h * k1); k3 = F(l + 0.5 * h * k2); k4 = F(l + h * k3)
        l = l + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return l


def purity(x):
    return max(abs(x.dot(cg).dot(x)) for cg in CG) / max(1e-300, np.linalg.norm(x) ** 2)


def sample_f(rng, sig=0.35):
    X = sum((rng.normal() + 1j * rng.normal()) * sig * G2[(a, b)] / 4 for (a, b) in G2 if a < b)
    base = np.zeros(32, dtype=complex); base[0] = 1; base[7] = rng.normal() + 1j * rng.normal()
    f = expm(X).dot(base)
    f = f / np.linalg.norm(f) * np.sqrt(rng.gamma(23.0))           # radial law of exp(-|f|^2) on the 23-dim cone
    return f


def lam(t):
    l = np.zeros(32, dtype=complex); l[0] = 1; l[7] = t
    return l


def bar(x):
    return -C.dot(np.conj(x))


if __name__ == '__main__':
    t00 = time.time()
    N = int(_os.environ.get('NSAMP', '300'))
    eps = float(_os.environ.get('EPS', '0.3'))
    reading = _os.environ.get('READING', 'R')
    kappa = 1.0 if reading == 'R' else 1j
    rng = np.random.default_rng(13)
    fs = [sample_f(rng) for _ in range(N)]
    pur = max(purity(f) for f in fs)
    ub = rng.normal(size=(11, 32)) + 1j * rng.normal(size=(11, 32))
    uR = rng.normal(size=(11, 11)) + 1j * rng.normal(size=(11, 11))
    ts = [float(x) for x in _os.environ.get('TS', '1,0.1,0.01,0.001,0.0001,1e-6').split(',')]
    res = []
    for t in ts:
        l0, lb0 = lam(t), bar(lam(t))
        raw_b = np.sum(b0_coef(l0, lb0) * ub); raw_R = np.sum(R0_coef(l0, lb0) * uR)
        vb, vR, pmax, etamin = [], [], 0.0, np.inf
        for f in fs:
            fb = bar(f)
            lp = flow(l0, fb, f, eps, kappa)
            lbp = bar(lp) if reading == 'R' else flow(lb0, f, fb, eps, kappa)
            pmax = max(pmax, purity(lp), purity(lbp))
            etamin = min(etamin, abs(eta(lp, lbp)) / (np.linalg.norm(lp) * np.linalg.norm(lbp)) ** 2)
            vb.append(np.sum(b0_coef(lp, lbp) * ub)); vR.append(np.sum(R0_coef(lp, lbp) * uR))
        vb, vR = np.array(vb), np.array(vR)
        r = dict(t=t, unsmoothed_b0=abs(raw_b), unsmoothed_R0=abs(raw_R),
                 smoothed_b0=abs(vb.mean()), smoothed_b0_se=float(np.std(vb) / np.sqrt(N)),
                 smoothed_R0=abs(vR.mean()), smoothed_R0_se=float(np.std(vR) / np.sqrt(N)),
                 max_abs_b0_sample=float(np.max(abs(vb))), purity_after_flow=pmax, min_rel_eta=float(etamin))
        res.append(r)
        print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}, round(time.time() - t00, 1), flush=True)
    json.dump(dict(reading=reading, eps=eps, N=N, sample_purity=pur, results=res),
              open('C0013-ck37-num-%s.json' % reading, 'w'), indent=1)
