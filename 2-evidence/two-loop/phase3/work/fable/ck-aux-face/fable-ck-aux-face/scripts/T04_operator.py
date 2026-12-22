"""T04: the brief's operator O = lambar_i * E, E = lam d/dlam + theta d/dtheta, in the toy, with the flow of (3.7).
Exact facts used (see report):  U E U^-1 = E + eps X_unb  (no logarithm), X_unb = Y1.d/dlam + (P g).d/dtheta,
   Y1 = P(lam,chi) f - gbar u0/alpha0 - chi u0 v0/alpha0^2 ,   <Y1>_g = (1 - 1/(t kappa)) P f + lam/(t alpha0).
 1  Grassmann check of <Y1>_g and of the two-point function used in D1 (one random sample)
 2  theta-probe on a grid: D1 = -eps [ <(lam.lambar')(Y1.lambar)> + eps <(lam.Pbar' gbar)((P g).lambar)> ] / |lam|^4.
    The second average has a double pole at the forward locus and converges only conditionally, so the grid values
    carry errors of order 1e-2.  They are superseded by the closed-form evaluation in T04b; kept here as a rough check.
 3  lam-probe: the eps^2 term of O_eps is eps^2 H^k_i d/dlam^k with H^k_i = < fbar_i <Y1>_g^k >_f.
    By covariance H = h1 delta + h2 lam^k lambar_i/|lam|^2 + h3 chi_lam^k (B lam)_i/|lam|^2; three contractions,
    evaluated from moments of the auxiliary measure (E rho^2 = 3, E p p' = E (1-p)(1-p') = 1/4), give (h1,h2,h3) = (1,0,-2),
    i.e. H = P(lam, lambar), the Hermitian-orthogonal tangent projector.
"""
import numpy as np, json, sys
from scipy import integrate
import grass as G
out = {}
eps = 1.0; t = 2.0
# ---- 1
rng = np.random.default_rng(5)
def rc(n): return rng.normal(size=n) + 1j*rng.normal(size=n)
lam = G.seg(rc(2), rc(2)); f = G.seg(rc(2), rc(2)); chi, g, gb = G.setup(lam, f)
kap = G.B(f, chi); a0 = G.B(lam, chi); b0 = G.B(lam, f)
e = G.gB(gb, g); u0 = G.gB(G.lift(lam), g); v0 = G.gB(G.lift(lam), gb)
Y1 = G.lift(f - chi*b0/a0) - G.vmul(gb, u0/a0) - G.vmul(G.lift(chi), G.gmul(u0, v0)/a0**2)
avgY1 = np.array([G.berezin_avg(Y1[i], e, t) for i in range(4)])
predY1 = (1 - 1/(t*kap))*(f - chi*b0/a0) + lam/(t*a0)
out["1_<Y1>_g_rel_err"] = float(np.linalg.norm(avgY1 - predY1)/np.linalg.norm(predY1))
x = rc(4); y = rc(4)
X = 2*G.gB(G.lift(x), gb); Y = 2*G.gB(G.lift(y), g)
out["1_two_point_rel_err"] = float(abs(G.berezin_avg(G.gmul(X, Y), e, t) - (-(4/t)*(G.B(y, x) - G.B(y, chi)*G.B(f, x)/kap)))/abs(G.berezin_avg(G.gmul(X, Y), e, t)))

# ---- 2  quadrature in (p, p', z = -1 + tau e^{i phi})
def seg(a, b): return np.stack([a[:, 0]*b[:, 0], a[:, 0]*b[:, 1], a[:, 1]*b[:, 0], a[:, 1]*b[:, 1]], 1)
def tw(c): return np.stack([np.conj(c[:, 1]), -np.conj(c[:, 0])], 1)
def Bv(u, v): return np.einsum("ni,ij,nj->n", u, G.Bm, v)
def integrand(s, rad, p, pp, psi):
    n = len(rad)
    lam = np.zeros((n, 4), dtype=complex); lam[:, 0] = s*eps
    lamc = np.zeros((n, 4), dtype=complex); lamc[:, 3] = s*eps
    c = np.stack([np.sqrt(p)*np.exp(-1j*psi), np.sqrt(1-p)*np.ones(n)], 1)*np.sqrt(rad)[:, None]
    d = np.stack([np.sqrt(pp), np.sqrt(1-pp)], 1).astype(complex)*np.sqrt(rad)[:, None]
    f = seg(c, d); chi = seg(tw(c), tw(d))
    kap = Bv(f, chi); a0 = Bv(lam, chi); b0 = Bv(lam, f); bb0 = Bv(lamc, chi)
    aeb = Bv(lamc, f) + eps*kap
    lbp = lamc + eps*chi - f*(eps*bb0/aeb)[:, None]
    LL = 2*Bv(lam, lbp)
    Y1 = (1 - 1/(t*kap))[:, None]*(f - chi*(b0/a0)[:, None]) + lam/(t*a0)[:, None]
    Y1L = 2*Bv(Y1, lamc)
    x = lam - (b0/aeb)[:, None]*lbp; y = lamc - (bb0/a0)[:, None]*lam
    XY = -(4/t)*(Bv(y, x) - Bv(y, chi)*Bv(f, x)/kap)
    return LL*Y1L, eps*XY
def D1(s, nu=14, nt1=40, nt2=20, nphi=64):
    ug, wu = np.polynomial.legendre.leggauss(nu); ug = 0.5*(ug + 1); wu = 0.5*wu*2*ug
    y1, w1 = np.polynomial.legendre.leggauss(nt1); y1 = 0.5*(y1 + 1); w1 = 0.5*w1
    y2, w2 = np.polynomial.legendre.leggauss(nt2); y2 = 0.5*(y2 + 1); w2 = 0.5*w2
    tau = np.concatenate([y1, 1.0/y2]); wt = np.concatenate([w1, w2/y2**2])
    pg, wp = np.polynomial.legendre.leggauss(nphi); pg = np.pi*(pg + 1); wp = np.pi*wp
    T_, F_ = np.meshgrid(tau, pg, indexing="ij")
    z = (-1 + T_*np.exp(1j*F_)).ravel(); wz = (np.outer(wt, wp)*T_).ravel()
    Sa = 0j; Sb = 0j; ws = 0.0
    for i in range(nu):
        for j in range(nu):
            p = ug[i]**2; pp = ug[j]**2; P = p*pp
            rad = s*np.sqrt(P)/np.abs(z)
            w = wu[i]*wu[j]*rad**5*np.exp(-rad**2)*(s*np.sqrt(P)/np.abs(z)**3)*wz/(2*np.pi)
            keep = (rad < 9.0) & (w > 1e-18); n = int(keep.sum()); ws += w.sum()
            A, Bq = integrand(s, rad[keep], np.full(n, p), np.full(n, pp), np.angle(z[keep]))
            Sa += (w[keep]*A).sum(); Sb += (w[keep]*Bq).sum()
    nrm = (s*eps)**4
    return {"s": s, "weight_sum": float(ws), "S_a": [float((Sa/nrm).real), float((Sa/nrm).imag)],
            "S_b": [float((Sb/nrm).real), float((Sb/nrm).imag)], "D1": float((-eps*(Sa + Sb)/nrm).real)}
out["2_theta_probe_grid(rough)"] = [D1(s, 10, 28, 14, 44) for s in (0.5, 1.0, 2.0)]
# ---- 3
m2 = integrate.quad(lambda r: r**7*np.exp(-r**2), 0, np.inf)[0]/integrate.quad(lambda r: r**5*np.exp(-r**2), 0, np.inf)[0]
Epp = 0.25; Eq = 0.25
c_trace = (m2 - 1) + 0 + 1                      # <fbar.f (1-1/rho^2)> - 0 + <fbar.lam/(2 alpha0)>
c_ll = (m2 - 1)*Epp - (m2 - 1)*Eq + 1           # contraction with lam^i lambar_k / |lam|^2
c_3 = 0.0                                        # contraction with chi_lam^i (B lam)_k : 2|b0|^2 - 2|b0|^2 + 0
A = np.array([[4, 1, 0.5], [1, 1, 0], [0.5, 0, 0.25]]); h = np.linalg.solve(A, np.array([c_trace, c_ll, c_3]))
out["3_mean_rho2"] = m2; out["3_contractions(trace, lam-lambar, third)"] = [c_trace, c_ll, c_3]
out["3_(h1,h2,h3)"] = [float(x) for x in h]
print(json.dumps(out, indent=1))
