"""S06: closed forms for the projector.
 1  R = 1/alpha - A/(2 alpha^2) - 4 A (A-alpha)^2/(alpha^2 beta),  A = K - alpha  (Cayley-Hamilton form):
    check P = 1 - G R L against the geometric projector
 2  the three tensor structures of CK (3.4) as transcribed by the reader:
      S1 = (gam_a fbar)(lam gam^a),
      S2 = (gam_a fbar)(lam gam^{ai} lam)(fbar gam_{bi} fbar)(lam gam^b),
      S3 = (gam_[ij fbar)(fbar gam_kl] fbar)(lam gam^{ij} lam)(lam gam^{kl})
    least-squares fit  P_perp = x1 S1/alpha + x2 S2/(alpha beta) + x3 S3/(alpha beta); report x and the residual,
    for two independent (lam, f) to see whether x is universal.  Reader's values: x = (1/4, 1/2, -3/4).
"""
import numpy as np, json, sys
from cliff11 import *
out = {}
def data(seed):
    rng = np.random.default_rng(seed)
    lam = random_pure(rng); lam /= np.linalg.norm(lam); f = random_pure(rng); f /= np.linalg.norm(f); chi = cc(f)
    return lam, chi
def g2(i, j): return GAM[i] @ GAM[j] if i != j else np.zeros((32, 32), dtype=complex)
fits = []
for seed in (20261121, 7):
    lam, chi = data(seed)
    al = br(lam, chi); Nl = two(lam); Nc = two(chi); be = np.sum(Nl*Nc)
    G = Ngen(chi); L = np.stack([lam @ CG[a] for a in range(11)], 0); K = L @ G; A = K - al*np.eye(11)
    P = tangent_projector(lam, chi); Pp = np.eye(32) - P
    R = np.eye(11)/al - A/(2*al**2) - 4*A @ (A - al*np.eye(11)) @ (A - al*np.eye(11))/(al**2*be)
    out["1_closed_form_rel_err_seed%d" % seed] = float(np.linalg.norm(G @ R @ L - Pp)/np.linalg.norm(Pp))
    S1 = G @ L
    S2 = G @ (Nl @ Nc.T) @ L          # (lam g^{ai} lam)(chi g_{bi} chi) = sum_i Nl[a,i] Nc[b,i]
    T = np.zeros((11, 11, 32), dtype=complex); M = np.zeros((11, 11, 32), dtype=complex)
    for i in range(11):
        for j in range(11):
            if i != j:
                T[i, j] = g2(i, j) @ chi; M[i, j] = lam @ C @ g2(i, j)
    W = (np.einsum("ija,kl->ijkla", T, Nc) - np.einsum("ika,jl->ijkla", T, Nc) + np.einsum("ila,jk->ijkla", T, Nc)
         + np.einsum("jka,il->ijkla", T, Nc) - np.einsum("jla,ik->ijkla", T, Nc) + np.einsum("kla,ij->ijkla", T, Nc))/6
    S3 = np.einsum("ijkla,ij,klb->ab", W, Nl, M)
    basis = np.stack([(S1/al).ravel(), (S2/(al*be)).ravel(), (S3/(al*be)).ravel()], 1)
    x, res, rk, sv = np.linalg.lstsq(basis, Pp.ravel(), rcond=None)
    resid = np.linalg.norm(basis @ x - Pp.ravel())/np.linalg.norm(Pp)
    fits.append({"seed": seed, "x": [[round(float(z.real), 8), round(float(z.imag), 8)] for z in x], "rel_resid": float(resid),
                 "rel_resid_with_reader_values": float(np.linalg.norm(basis @ np.array([0.25, 0.5, -0.75]) - Pp.ravel())/np.linalg.norm(Pp))})
out["2_fit"] = fits
print(json.dumps(out, indent=1))
