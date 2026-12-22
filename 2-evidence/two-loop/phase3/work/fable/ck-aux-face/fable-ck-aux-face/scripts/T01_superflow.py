"""T01: the full (g, gbar)-completed flow in the toy, by direct integration of the vector field
X = [Q_tot, g.W + fbar.V] in the Grassmann algebra, against closed forms.
 1  alpha is exactly conserved up to +tau*kappa, lam' stays on the cone (q = 0) to all nilpotent orders
 2  lam' = lam + eps f + m chi + gbar rho,  theta' - theta = eps g + rho chi,  m = -(eps b0 + v_eps rho)/alpha_eps,
    with rho = int_0^eps dsigma (alpha_eps/alpha_sigma)^(e/kappa) [ -u0/alpha_s + s b0 a/alpha_s^2 + u0 a (V_s - V_eps)/alpha_s ]
 3  Berezin average: <(P_nu gbar) rho> = [lam - (alpha0/kappa) f - chi b0 (eps kappa - alpha0)/(kappa alpha_eps)] * Lam,
    Lam = L/(t kappa) - L^2/(2 t^2 kappa^2),  L = ln(alpha_eps/alpha0)
"""
import numpy as np, json, sys
from grass import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261121
rng = np.random.default_rng(seed); out = {"seed": seed}
def rc(n): return rng.normal(size=n) + 1j * rng.normal(size=n)
lam = seg(rc(2), rc(2)); f = seg(rc(2), rc(2)); eps = 0.7; t = 2.0
chi, g, gb = setup(lam, f)
kap = B(f, chi); a0 = B(lam, chi); b0 = B(lam, f)
out["kappa_is_half_norm2"] = float(abs(kap - 0.5 * np.vdot(f, f)))
out["tau_star_over_eps"] = [float((-a0 / kap / eps).real), float((-a0 / kap / eps).imag)]
F = lift(f); CH = lift(chi)
e = gB(gb, g); a = gB(CH, g); c = gB(F, gb); u0 = gB(lift(lam), g); v0 = gB(lift(lam), gb)

def rhs(L, TH):
    al = gB(L, CH); ia = ginv(al)
    u = gB(L, g); v = gB(L, gb); bf = gB(L, F)
    dL = F - vmul(CH, gmul(bf, ia)) - vmul(gb, gmul(u, ia)) - vmul(CH, gmul(gmul(u, v), gmul(ia, ia)))
    dT = g - vmul(CH, gmul(u, ia))
    return dL, dT
L = lift(lam); TH = np.zeros((4, DIM), dtype=complex)
n = 2000; h = eps / n
for _ in range(n):
    k1 = rhs(L, TH); k2 = rhs(L + 0.5*h*k1[0], TH); k3 = rhs(L + 0.5*h*k2[0], TH); k4 = rhs(L + h*k3[0], TH)
    L = L + (h/6)*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]); TH = TH + (h/6)*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
al_e = gB(L, CH)
out["1_alpha_eps_err"] = float(np.linalg.norm(al_e - const(a0 + eps*kap)))
qv = gB(L, L); out["1_purity_all_orders"] = float(np.linalg.norm(qv))

# closed form for rho by Gauss-Legendre in sigma (integrand is smooth on [0,eps] for this sample)
xs, ws = np.polynomial.legendre.leggauss(80); xs = 0.5*eps*(xs + 1); ws = 0.5*eps*ws
a_eps = a0 + eps*kap
def Vdiff(s):   # V_s - V_eps = -int_s^eps v_r / alpha_r^2 dr,  v_r = v0 + r c
    al_s = a0 + s*kap
    return -( (v0 - c*(a0/kap)) * ((1/al_s - 1/a_eps)/kap) + c * (np.log(a_eps/al_s)/kap**2) )
rho = np.zeros(DIM, dtype=complex)
for s, w in zip(xs, ws):
    al_s = a0 + s*kap
    pref = gexp(e * (np.log(a_eps/al_s)/kap))
    br = -u0/al_s + (s*b0/al_s**2)*a + gmul(gmul(u0, a), Vdiff(s))/al_s
    rho += w * gmul(pref, br)
v_eps = v0 + eps*c
m = -(const(eps*b0) + gmul(v_eps, rho)) / a_eps
Lcf = lift(lam) + eps*F + smul(m, CH) + vmul(gb, rho)
THcf = eps*g + smul(rho, CH)
out["2_lam_prime_closed_form_err"] = float(np.linalg.norm(L - Lcf) / np.linalg.norm(L))
out["2_theta_shift_closed_form_err"] = float(np.linalg.norm(TH - THcf) / np.linalg.norm(TH))
out["2_rho_squared"] = float(np.linalg.norm(gmul(rho, rho)))

# Berezin average of lam' against the formula
avg = np.array([berezin_avg(L[i], e, t) for i in range(4)])
Lg = np.log(a_eps/a0); Lam = Lg/(t*kap) - Lg**2/(2*t**2*kap**2)
pred = lam + eps*f - (eps*b0/a_eps)*chi + (lam - (a0/kap)*f - chi*b0*(eps*kap - a0)/(kap*a_eps))*Lam
out["3_berezin_avg_vs_formula_rel_err"] = float(np.linalg.norm(avg - pred)/np.linalg.norm(avg - lam))
out["3_size_of_nilpotent_part_rel"] = float(np.linalg.norm(avg - (lam + eps*f - (eps*b0/a_eps)*chi))/np.linalg.norm(avg - lam))
out["3_theta_shift_avg_is_zero"] = float(max(abs(berezin_avg(TH[i], e, t)) for i in range(4)))
print(json.dumps(out, indent=1))
