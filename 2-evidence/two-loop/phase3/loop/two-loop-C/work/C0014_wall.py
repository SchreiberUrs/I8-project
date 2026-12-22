"""C14.2 (track C): the wall of CK's (3.7) in 11D, sampled, at a point away from the Cartan locus (l = e0 + e7).

Fable (REPORT-ck-smoothing sec. 3.5): along the flow l_tau = pi_fb(l + tau eps f), the projector P(l_tau, fb) has a pole at
tau* = -(l fb)/(eps (f fb)) (alpha(l_tau, fb) = (l fb) + tau eps (f fb) is linear in tau).  The theta-translation
eps int_0^1 P(l_tau, fb) g dtau and the (g gbar)-drift of l therefore contain log((alpha + eps f fb)/alpha); along real
tau they jump by 2 pi i x residue when tau* crosses [0,1] (the wall).
Computed (complex tau, l_tau from the exact projection pi_fb of Fable G2, no ODE):
 (a) Res_{tau*} P(l_tau, fb) g for generic g in T_f and for g = f; whether it lies in N(fb) = span{g_a fb}.
 (b) The first (g, gbar)-paired term of b0 (C0013_ck37_ferm), on two branches.  With J(1,tau) = dpi at
     l_tau + (1 - tau) eps f = P(l_1, fb) (Fable G3/G4: independent of tau), the drift response is
        l_1^(1) = -eps P(l_1, fb) int_0^1 w(l_tau) dtau ,   w = sum_ij (M^-1)_ij dP(along ebar_j) e_i ,
     so the other branch changes it by -eps P(l_1, fb) 2 pi i Res_{tau*} w  whenever the deformed path passes tau* on the
     other side, i.e. for 0 < Re tau* < 1 (sign of Im tau*).  Reported: the sampled average of that change of
     d c_b0(l_1) . l_1^(1), against the average of the term itself.
SAMPLED (floating point; Haar-type f).  Reading (R).
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import null_space
from C0013_ck37_num import G, C, CG, AX, b0_coef, bar, flow
from C0013_ck37_ferm import proj_parts, tangent, w_vec
from C0014_deriv import lam_k, sample_f_haar


def pi_proj(nu, fb):
    """Fable G2: the unique point of the cone in nu + N(fb): solve (nu g^b nu) + 2 K^b_a c^a = 0, K^b_a = (nu g^b g_a fb)."""
    q = np.array([nu.dot(CG[b]).dot(nu) for b in AX])
    K = np.array([[nu.dot(CG[b]).dot(G[a]).dot(fb) for a in AX] for b in AX])
    c = np.linalg.lstsq(2 * K, -q, rcond=None)[0]
    return nu + sum(c[a] * G[a].dot(fb) for a in AX)


def P_of(l, fb):
    return np.eye(32) - proj_parts(l, fb)[0]


def residue(fun, tau0, rad, n=64):
    acc = 0
    for k in range(n):
        z = np.exp(2j * np.pi * k / n)
        acc = acc + fun(tau0 + rad * z) * rad * z / n        # (1/2 pi i) oint f dtau with dtau = i rad z dphi
    return acc


if __name__ == '__main__':
    t00 = time.time()
    N = int(_os.environ.get('NSAMP', '400')); eps = 0.3
    rng = np.random.default_rng(1405)
    l = lam_k(1.0, 7); lb = bar(l)
    ub = rng.normal(size=(11, 32)) + 1j * rng.normal(size=(11, 32))
    c_b0 = lambda x, xb: np.sum(b0_coef(x, xb) * ub)
    checks, d_terms, branch_changes = [], [], []
    for n in range(N):
        f = sample_f_haar(rng); fb = bar(f)
        alpha = l.dot(C).dot(fb); ff = f.dot(C).dot(fb)
        tstar = -alpha / (eps * ff)
        lam_tau = lambda tau: pi_proj(l + tau * eps * f, fb)
        E = tangent(f); Eb = tangent(fb); Minv = np.linalg.inv(Eb.T.dot(C).dot(E)); K = (E, Eb, Minv)
        rad = 0.05 * min(1.0, abs(tstar)) + 1e-3
        if n < 12:      # (a) residues of the theta-translation
            g = E.dot(rng.normal(size=E.shape[1]) + 1j * rng.normal(size=E.shape[1]))
            Rg = residue(lambda tau: P_of(lam_tau(tau), fb).dot(g), tstar, rad)
            Rf = residue(lambda tau: P_of(lam_tau(tau), fb).dot(f), tstar, rad)
            Nb = np.stack([G[a].dot(fb) for a in AX], axis=1)
            off_N = np.linalg.norm(Rg - Nb.dot(np.linalg.lstsq(Nb, Rg, rcond=None)[0])) / max(1e-300, np.linalg.norm(Rg))
            l1 = lam_tau(1.0); l1_ode = flow(l, fb, f, eps, 1.0)
            checks.append(dict(tstar=[float(tstar.real), float(tstar.imag)], res_generic_g=float(np.linalg.norm(Rg)),
                               res_g_eq_f=float(np.linalg.norm(Rf)), res_rel_offN=float(off_N),
                               pi_vs_flow=float(np.linalg.norm(l1 - l1_ode) / np.linalg.norm(l1))))
            print(checks[-1], round(time.time() - t00, 1), flush=True)
        # (b) the first paired term of b0, real branch, and its change on the other branch
        taus, wts = np.polynomial.legendre.leggauss(16); taus = (taus + 1) / 2; wts = wts / 2
        Iw = sum(wt * w_vec(lam_tau(tau), fb, f, K) for tau, wt in zip(taus, wts))
        l1 = lam_tau(1.0); lb1 = bar(l1); P1 = P_of(l1, fb)
        h = 1e-6
        dc = lambda v: (c_b0(l1 + h * v, lb1) - c_b0(l1 - h * v, lb1)) / (2 * h)
        d_terms.append(dc(-eps * P1.dot(Iw)))
        if 0 < tstar.real < 1:
            Rw = residue(lambda tau: w_vec(lam_tau(tau), fb, f, K), tstar, rad)
            branch_changes.append(dc(-eps * P1.dot(2j * np.pi * np.sign(tstar.imag) * Rw)))
        else:
            branch_changes.append(0.0)
    d_terms, branch_changes = np.array(d_terms), np.array(branch_changes)
    frac = float(np.mean(branch_changes != 0))
    out = dict(eps=eps, N=N, point='e0 + e7', residue_checks=checks,
               paired_term_mean=float(abs(d_terms.mean())), paired_term_se=float(np.std(d_terms) / np.sqrt(N)),
               branch_change_mean=float(abs(branch_changes.mean())), branch_change_se=float(np.std(branch_changes) / np.sqrt(N)),
               fraction_with_tstar_in_strip=frac,
               branch_change_median_abs_nonzero=float(np.median(np.abs(branch_changes[branch_changes != 0]))) if frac > 0 else 0.0,
               paired_term_median_abs=float(np.median(np.abs(d_terms))), seconds=round(time.time() - t00, 1))
    print({k: v for k, v in out.items() if k != 'residue_checks'})
    json.dump(out, open('C0014-wall.json', 'w'), indent=1)
