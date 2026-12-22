"""S04: exact toy on the quadric cone V = {q=0} in C^4 (rank-one 2x2 matrices), where the CK-type
translation is pi_chi(nu) = nu - q(nu)/(2B(nu,chi)) chi and P(lam,chi) v = v - chi B(lam,v)/B(lam,chi).
 a (exact, rational numbers)  theta-shift integrand P(lam_tau,chi) g as a function of tau: partial fractions;
    coefficient of the simple pole (= coefficient of the logarithm after integrating tau in [0,1]):
    zero for g = f, nonzero for a generic tangent g
 b (Monte Carlo)  f-average of the lam-holomorphic matrix P(lam, fbar) equals the Hermitian-orthogonal
    projector 1 - 2 chi_lam B(lam,.)/|lam|^2, which depends on conj(lam)
"""
import sympy as sp, numpy as np, json, sys, time
T0 = time.time()
out = {}
def q(u): return u[0]*u[3] - u[1]*u[2]
def B(u, v): return sp.Rational(1, 2)*(u[0]*v[3] + u[3]*v[0] - u[1]*v[2] - u[2]*v[1])
def seg(a, b): return sp.Matrix([a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]])
R = sp.Rational
lam = seg([R(2), R(3)], [R(1), R(-5)]); f = seg([R(1), R(4)], [R(7), R(2)]); chi = seg([R(3), R(-1)], [R(2), R(5)])
g_tan = seg([R(5), R(-2)], [R(7), R(2)]) + seg([R(1), R(4)], [R(-3), R(1)])     # tangent to V at f
assert q(lam) == 0 and q(f) == 0 and q(chi) == 0 and B(f, g_tan) == 0
tau = sp.symbols("tau"); eps = sp.Rational(1, 3)
nu = lam + tau*eps*f
lam_tau = (nu - q(nu)/(2*B(nu, chi))*chi).applyfunc(sp.cancel)
assert sp.cancel(q(lam_tau)) == 0
def integrand(g): return (g - chi*B(lam_tau, g)/B(lam_tau, chi)).applyfunc(sp.cancel)
tau_star = sp.solve(sp.Eq(B(nu, chi), 0), tau)[0]
def simple_pole_coeff(g):
    I = integrand(g)
    return [sp.cancel(sp.diff(sp.cancel(I[i]*(tau - tau_star)**2), tau).subs(tau, tau_star)) for i in range(4)]
rf = simple_pole_coeff(f); rg = simple_pole_coeff(g_tan)
out["a_tau_star"] = str(tau_star)
out["a_log_coeff_for_g=f"] = [str(x) for x in rf]
out["a_log_coeff_for_generic_tangent_g"] = [str(x) for x in rg]
kap = B(f, chi); a0 = B(lam, chi)
pred = [sp.cancel(-(B(lam, g_tan)*kap - B(lam, f)*B(g_tan, chi))/(eps*kap**2)*chi[i]) for i in range(4)]
out["a_matches_hand_formula"] = all(sp.cancel(rg[i] - pred[i]) == 0 for i in range(4))
ex = sp.integrate(sp.apart(integrand(g_tan)[0], tau), (tau, 0, 1))
out["a_eps"] = str(eps)
out["a_integrated_component0"] = str(ex)
out["a_integral_contains_log"] = bool(ex.has(sp.log))
ex_f = sp.integrate(sp.apart(integrand(f)[0], tau), (tau, 0, 1))
out["a_integral_for_g=f"] = str(sp.nsimplify(sp.logcombine(ex_f, force=True)))

print("exact part done", round(time.time()-T0, 2), file=sys.stderr)
# b
rng = np.random.default_rng(20261121)
def segn(a, b): return np.stack([a[..., 0]*b[..., 0], a[..., 0]*b[..., 1], a[..., 1]*b[..., 0], a[..., 1]*b[..., 1]], -1)
def Bn(u, v): return 0.5*(u[..., 0]*v[..., 3] + u[..., 3]*v[..., 0] - u[..., 1]*v[..., 2] - u[..., 2]*v[..., 1])
def J(fb): return np.stack([fb[..., 3], -fb[..., 2], -fb[..., 1], fb[..., 0]], -1)
n = 1_000_000
def s3(n):
    z = rng.normal(size=(n, 2)) + 1j*rng.normal(size=(n, 2)); return z/np.linalg.norm(z, axis=1, keepdims=True)
fh = segn(s3(n), s3(n))                   # uniform on the link (product Fubini-Study); radial part drops out (degree 0)
ch = J(np.conj(fh))
l = segn(np.array([0.6+0.3j, -0.2+0.9j]), np.array([0.4-0.7j, 1.1+0.2j]))
w = ch / Bn(l, ch)[:, None]
mean = w.mean(0); err = w.std(0)/np.sqrt(n)
chl = J(np.conj(l)); pred_v = chl / Bn(l, chl)
out["b_MC_mean_of_chi/B(lam,chi)"] = [[round(float(z.real), 4), round(float(z.imag), 4)] for z in mean]
out["b_prediction_chi_lam/B(lam,chi_lam)"] = [[round(float(z.real), 4), round(float(z.imag), 4)] for z in pred_v]
out["b_naive_stat_err"] = [round(float(e), 4) for e in err]
out["b_max_abs_dev"] = float(np.max(abs(mean - pred_v)))
print(json.dumps(out, indent=1))
