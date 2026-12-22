"""T02: Test 0.  Does the completed smoothing commute with Q on the function theta^j ?
Q theta = lam, <theta'> = theta exactly, so covariance would need <lam'> = lam.
By symmetry <lam'> - lam = A(s) lam, s = |lam|/eps.  A(s) from
 (a) the exact Berezin formula of T01 + analytic average over the phase of f + 2D quadrature,
 (b) plain Monte Carlo over f of the same per-sample formula (cross-check of (a), incl. the phase averages).
Split of (a):  A = A_body + A_nil,  A_body from -eps b0 chi/alpha_eps,  A_nil from the (g,gbar) completion.
"""
import numpy as np, json, sys
from scipy import integrate, special
from grass import *
Li2 = lambda x: special.spence(1.0 - x)
def pieces(R):
    lnR = np.log(R); l1 = np.log1p(-R)
    ell = -lnR
    S2 = lnR**2 - np.pi**2/3 + 2*Li2(R)
    m1 = -lnR + 2*l1
    m2 = -lnR**2 + np.pi**2/3 - 2*Li2(R) + 2*(lnR - l1)**2 - 2*np.pi**2/3
    return ell, S2, m1, m2
def integrands(rho, P, s):
    R = s*np.sqrt(P)/rho
    h0 = -np.log(P); h = -(1+P)*np.log(P) - 2*(1-P)
    ell, S2, m1, m2 = pieces(R)
    w = rho**5*np.exp(-rho**2)
    body = -h
    nil = (1-P)*h0*(ell/rho**2 - S2/(2*rho**4)) - h*(m1/rho**2 - m2/(2*rho**4))
    return w*body, w*nil
def A_quad(s):
    fb = lambda rho, P: integrands(rho, P, s)[0]
    fn = lambda rho, P: integrands(rho, P, s)[1]
    opts = dict(epsabs=1e-10, epsrel=1e-10)
    Ab, eb = integrate.dblquad(fb, 0, 1, lambda P: s*np.sqrt(P), lambda P: np.inf, **opts)
    An, en = integrate.dblquad(fn, 0, 1, lambda P: s*np.sqrt(P), lambda P: np.inf, **opts)
    return Ab, An, eb, en
def A_mc(s, n, rng, eps=1.0, t=2.0):
    lam = s*eps*seg(np.array([1.0, 0j]), np.array([1.0, 0j]))
    def s3(n):
        z = rng.normal(size=(n, 2)) + 1j*rng.normal(size=(n, 2)); return z/np.linalg.norm(z, axis=1, keepdims=True)
    cdir, ddir = s3(n), s3(n)
    rho = np.sqrt(rng.gamma(3.0, 1.0, size=n))           # density rho^5 exp(-rho^2)
    f = rho[:, None]*np.stack([cdir[:, 0]*ddir[:, 0], cdir[:, 0]*ddir[:, 1], cdir[:, 1]*ddir[:, 0], cdir[:, 1]*ddir[:, 1]], 1)
    chi = np.stack([np.conj(f[:, 3]), -np.conj(f[:, 2]), -np.conj(f[:, 1]), np.conj(f[:, 0])], 1)
    Bv = lambda u, v: np.einsum("...i,ij,...j->...", u, Bm, v)
    kap = Bv(f, chi).real; a0 = Bv(lam[None, :], chi); b0 = Bv(lam[None, :], f); a_eps = a0 + eps*kap
    Lg = np.log(a_eps/a0); Lam = Lg/(t*kap) - Lg**2/(2*t**2*kap**2)
    body = -(eps*b0/a_eps)[:, None]*chi
    nil = (lam[None, :] - (a0/kap)[:, None]*f - chi*(b0*(eps*kap - a0)/(kap*a_eps))[:, None])*Lam[:, None]
    lb = np.conj(lam); nrm = np.vdot(lam, lam).real
    xb = (body @ lb)/nrm; xn = (nil @ lb)/nrm
    return (xb.mean(), xb.std()/np.sqrt(n)), (xn.mean(), xn.std()/np.sqrt(n))
out = {"rows": []}
rng = np.random.default_rng(20261121)
for s in (0.25, 0.5, 1.0, 2.0, 4.0):
    Ab, An, eb, en = A_quad(s)
    row = {"s": s, "A_body": Ab, "A_nil": An, "A_total": Ab + An, "quad_err": [eb, en]}
    if s in (0.5, 1.0, 2.0):
        (mb, sb), (mn, sn) = A_mc(s, 2_000_000, rng)
        row["MC_body"] = [float(mb.real), float(mb.imag), float(sb)]
        row["MC_nil"] = [float(mn.real), float(mn.imag), float(sn)]
    out["rows"].append(row)
print(json.dumps(out, indent=1))
