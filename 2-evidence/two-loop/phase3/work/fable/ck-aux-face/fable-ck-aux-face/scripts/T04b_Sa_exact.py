"""T04b: S_a and S_b of T04 (theta-probe of O = lambar_i E) by analytic phase average + radial integration in closed form (incomplete gamma) + 2D Gauss-Legendre.
S_a/|lam|^4 = 1/s^2 + E[term2]/s^4,  term2 supported on rho < s sqrt(p p')."""
import numpy as np, json
from scipy import special
def Sa(s, n=400):
    u, w = np.polynomial.legendre.leggauss(n); u = 0.5*(u + 1); w = 0.5*w*2*u
    p = (u**2)[:, None]; pp = (u**2)[None, :]; W = w[:, None]*w[None, :]
    P = p*pp; x0 = s*s*P; q = (1 - p)*(1 - pp)
    # radial moments on rho < s sqrt(P):  M_k = int_0^{x0^(1/2)} rho^(5+2k) e^{-rho^2} d rho = gamma(3+k, x0)/2
    M0 = 0.5*special.gammainc(3, x0)*special.gamma(3); M1 = 0.5*special.gammainc(4, x0)*special.gamma(4)
    # term2 = -(s^2/2) q [ 2 (rho^2 - 1) + (2 - 2 (rho^2 - 1) q)/P ]
    val = -(s*s/2)*q*(2*(M1 - M0) + (2*M0 - 2*(M1 - M0)*q)/P)
    return 1/s**2 + float((W*val).sum())/s**4

# S_b by the same method:  S_b/|lam|^4 = -(1/s^2) [ 1 + E( 1_{rho < s sqrt(P)} q/P ) ]   (phase average: the R<1 terms cancel)
def Sb(s, n=400):
    u, w = np.polynomial.legendre.leggauss(n); u = 0.5*(u + 1); w = 0.5*w*2*u
    p = (u**2)[:, None]; pp = (u**2)[None, :]; W = w[:, None]*w[None, :]
    P = p*pp; q = (1 - p)*(1 - pp)
    prob = special.gammainc(3, s*s*P)            # P(rho^2 < s^2 P) for density rho^5 exp(-rho^2)
    return -(1/s**2)*(1 + float((W*prob*q/P).sum()))
out2 = {}
for s in (0.25, 0.5, 1.0, 2.0, 4.0):
    a, b = Sa(s), Sb(s)
    out2[str(s)] = {"S_a": a, "S_b": b, "D1 = -(S_a + S_b)": -(a + b), "n=200 check": -(Sa(s, 200) + Sb(s, 200))}
print(json.dumps({"theta_probe_exact": out2}, indent=1))
