"""S01: the CK translation as a projection.  Checks, for random data:
 A  for pure chi: chi C gam_a gam^b gam_d chi = 0, so span{gam_a chi} (9-dim) lies in the cone
 B  pure-spinor condition on nu + gam_a chi c^a is LINEAR in c; solvable; solution pure
 C  K(nu,chi) has rank 9, right kernel = two-plane of chi; K(nu+n,chi)=K(nu,chi) for n in span
 D  the closed form agrees with the flow of the vector field f.P(lam,chi).d/dlam (RK4)
 E  P(lam,chi) is a projector of rank 23, P_perp of trace 9, kills span{gam_a chi}, fixes T_lam
 F  d pi_chi at nu equals P(pi_chi(nu),chi)
 G  inverse map: pi_chi(lam' - eps f) = lam
 H  alpha is invariant: <lam',chi> = <lam + eps f, chi>
"""
import numpy as np, json, sys
from cliff11 import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261121
rng = np.random.default_rng(seed)
out = {"seed": seed}
lam = random_pure(rng); f = random_pure(rng); chi = cc(f); eps = 0.37
# A
G = Ngen(chi)
errA = 0.0
for b in range(11):
    M = G.T @ CG[b] @ G          # (gam_a chi) C gam^b (gam_d chi)
    errA = max(errA, np.linalg.norm(M))
out["A_quadratic_term_norm"] = float(errA); out["A_dim_span"] = int(np.linalg.matrix_rank(G, tol=1e-9))
# B
nu = lam + eps * f
lp, res, c = proj(nu, chi, want_resid=True)
out["B_lstsq_resid"] = float(res); out["B_pure_resid"] = float(np.linalg.norm(vec(lp)))
nu_r = rng.normal(size=32) + 1j * rng.normal(size=32)
lr, res_r, _ = proj(nu_r, chi, want_resid=True)
out["B_random_nu_resid"] = float(res_r); out["B_random_nu_pure"] = float(np.linalg.norm(vec(lr)))
# C
K = Kmat(nu, chi); sv = np.linalg.svd(K, compute_uv=False)
out["C_singular_values"] = [float(x) for x in sv]
Nchi = two(chi)
out["C_K_kills_plane_of_chi"] = float(np.linalg.norm(K @ Nchi))
n = G @ (rng.normal(size=11) + 1j * rng.normal(size=11))
out["C_K_invariance"] = float(np.linalg.norm(Kmat(nu + n, chi) - K))
# D  flow
def field(l):
    return tangent_projector(l, chi) @ f
l = lam.copy(); nst = 400; h = eps / nst
for _ in range(nst):
    k1 = field(l); k2 = field(l + 0.5*h*k1); k3 = field(l + 0.5*h*k2); k4 = field(l + h*k3)
    l = l + (h/6)*(k1 + 2*k2 + 2*k3 + k4)
out["D_flow_vs_closed_form"] = float(np.linalg.norm(l - lp) / np.linalg.norm(lp))
# E
P = tangent_projector(lam, chi)
out["E_idempotent"] = float(np.linalg.norm(P @ P - P)); out["E_trace_Pperp"] = float(np.real(np.trace(np.eye(32) - P)))
T, rk = tangent_basis(lam)
out["E_fixes_tangent"] = float(np.linalg.norm(P @ T - T)); out["E_kills_span"] = float(np.linalg.norm(P @ G))
# F
d = 1e-6; v = rng.normal(size=32) + 1j * rng.normal(size=32)
num = (proj(nu + d*v, chi) - proj(nu - d*v, chi)) / (2*d)
out["F_dpi_equals_P_at_image"] = float(np.linalg.norm(num - tangent_projector(lp, chi) @ v) / np.linalg.norm(num))
# G, H
out["G_inverse"] = float(np.linalg.norm(proj(lp - eps*f, chi) - lam))
out["H_alpha_invariant"] = float(abs(br(lp, chi) - br(nu, chi)))
out["alpha_lam_chi"] = [float(np.real(br(lam, chi))), float(np.imag(br(lam, chi)))]
out["ff_bar"] = float(np.real(br(f, chi)))
print(json.dumps(out, indent=1))
