"""S02: singular loci of the smoothing.
 1  P(lam,chi) at alpha(lam,chi)->0 and at beta(lam,chi)->0: pole order, rank of leading part,
    and whether the leading part is a tangent direction lying in span{gam_a chi}
 2  P(lam(t),chi) on the normal line lam(t)=e0+t e7 as t->0: bounded? direction dependent?
 3  forward pole alpha(lam+eps f,chi)->0: |lam'| ~ 1/delta ; b0 coefficient ~ delta^1
 4  b0 and R0 coefficients at lam'(t), contour partner, at t=0: finite
 5  residue in tau of P(lam_tau,chi) g at the pole of the flow: zero for g=f, nonzero for generic tangent g
 6  real Jacobian of f -> lam' (46x46): sign statistics
"""
import numpy as np, json, sys
from cliff11 import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261121
rng = np.random.default_rng(seed)
out = {"seed": seed}

def alpha(l, chi): return br(l, chi)
def beta(l, chi): return np.sum(two(l) * two(chi))

def secant(g, s0, s1, it=60):
    g0, g1 = g(s0), g(s1)
    for _ in range(it):
        if abs(g1 - g0) < 1e-300: break
        s2 = s1 - g1 * (s1 - s0) / (g1 - g0)
        s0, g0, s1, g1 = s1, g1, s2, g(s2)
        if abs(g1) < 1e-13: break
    return s1, abs(g1)

def b0coef(l, lb):
    """B[i,alpha] = sum_{a<b} 2 Nbar_ab (l C gam^a gam^b gam^i)_alpha / eta ;  R0[a,b] = Nbar_ab/eta"""
    Nb = two(lb); et = np.sum(two(l) * Nb)
    B = np.zeros((11, 32), dtype=complex)
    for (a, b) in PAIRS:
        row = l @ CGG[(a, b)]
        for i in range(11):
            B[i] += 2 * Nb[a, b] * (row @ GAM[i])
    return B / et, Nb / et, et

psi = cc(random_pure(rng)); lam0 = random_pure(rng); v = rng.normal(size=32) + 1j*rng.normal(size=32)
f = random_pure(rng); f = f / np.linalg.norm(f); chi = cc(f)
lam0 = lam0 / np.linalg.norm(lam0); v = v / np.linalg.norm(v)
lam_s = lambda s: proj(lam0 + s*v, psi)

# ---- 1
res = {}
for name, fn in (("alpha", alpha), ("beta", beta)):
    s_star, g = secant(lambda s: fn(lam_s(s), chi), 0.3+0.2j, 0.31+0.25j)
    ls = lam_s(s_star)
    norms = []
    for d in (1e-2, 1e-3, 1e-4):
        P = tangent_projector(lam_s(s_star + d), chi)
        norms.append(np.linalg.norm(P))
    slope = [float(np.log(norms[i+1]/norms[i])/np.log(10)) for i in range(2)]
    P = tangent_projector(lam_s(s_star + 1e-4), chi)
    sv = np.linalg.svd(P, compute_uv=False)
    u, s_, vh = np.linalg.svd(P)
    lead = u[:, 0]                          # direction of the blowing-up part
    T, _ = tangent_basis(ls)
    in_T = np.linalg.norm(lead - T @ (T.conj().T @ lead))
    Gq, _ = np.linalg.qr(Ngen(chi))
    Gq = Gq[:, :9]
    in_N = np.linalg.norm(lead - Gq @ (Gq.conj().T @ lead))
    res[name] = {"root_resid": float(g), "other_invariant_at_root": float(abs((beta if name == "alpha" else alpha)(ls, chi))),
                 "normP_at_1e-2_1e-3_1e-4": [float(x) for x in norms], "growth_exponent": slope,
                 "sv_ratio_2nd_to_1st": float(sv[1]/sv[0]),
                 "lead_dir_dist_to_T_lam": float(in_T), "lead_dir_dist_to_span": float(in_N)}
out["1_projector_poles"] = res

# ---- 2
e0, e7, e11 = fock(0), fock(7), fock(11)
out["2_cartan_line"] = {}
for nm, e in (("e7", e7), ("e11", e11)):
    nr = []; bt = []
    for t in (1e-1, 1e-2, 1e-3, 1e-4):
        l = e0 + t*e
        nr.append(float(np.linalg.norm(tangent_projector(l, chi)))); bt.append(float(abs(beta(l, chi))/t))
    out["2_cartan_line"][nm] = {"normP_t=1e-1..1e-4": nr, "beta_over_t": bt}
P7 = tangent_projector(e0 + 1e-5*e7, chi); P11 = tangent_projector(e0 + 1e-5*e11, chi)
out["2_cartan_line"]["limit_differs_between_directions"] = float(np.linalg.norm(P7 - P11))

# ---- 3
eps = 0.5
s_star, g = secant(lambda s: alpha(lam_s(s) + eps*f, chi), 0.3+0.2j, 0.31+0.25j)
rows = []
for d in (1e-2, 1e-3, 1e-4):
    lp = proj(lam_s(s_star + d) + eps*f, chi)
    B, R0, et = b0coef(lp, cc(lp))
    rows.append([float(np.linalg.norm(lp)), float(np.linalg.norm(B)), float(np.linalg.norm(R0))])
out["3_forward_pole"] = {"root_resid": float(g), "cols": "|lam'|, |b0 coef|, |R0 coef| at delta=1e-2,1e-3,1e-4", "rows": rows,
    "exponents": [[float(np.log(rows[i+1][j]/rows[i][j])/np.log(10)) for j in range(3)] for i in range(2)]}

# ---- 4
rows = []
for t in (0.3, 1e-1, 1e-2, 1e-3, 0.0):
    l = e0 + t*e7
    lp = proj(l + eps*f, chi)
    B, R0, et = b0coef(lp, cc(lp))
    rows.append([t, float(np.linalg.norm(B)), float(np.linalg.norm(R0)), float(abs(et))])
out["4_normal_line_fixed_f"] = {"cols": "t, |b0 coef(lam')|, |R0 coef(lam')|, |eta'|", "rows": rows}
rows = []
for t in (0.3, 1e-1, 1e-2, 1e-3):
    l = e0 + t*e7
    B, R0, et = b0coef(l, cc(l))
    rows.append([t, float(np.linalg.norm(B)), float(np.linalg.norm(R0)), float(abs(et))])
out["4_unsmoothed_for_comparison"] = {"rows": rows}

# ---- 5
lam = lam0; a0 = alpha(lam, chi); kap = eps * np.real(br(f, chi))
tau_star = -a0 / kap
Tf, _ = tangent_basis(f)
gtan = Tf @ (rng.normal(size=23) + 1j*rng.normal(size=23))
def resid_tau(g, rad=1e-2, n=96):
    acc = np.zeros(32, dtype=complex)
    for k in range(n):
        ph = np.exp(2j*np.pi*k/n); tau = tau_star + rad*ph
        l_tau = proj(lam + tau*eps*f, chi)
        acc += (tangent_projector(l_tau, chi) @ g) * (rad*ph) / n
    return acc
r_f = resid_tau(f); r_g = resid_tau(gtan); r_g2 = resid_tau(gtan, rad=2e-2)
out["5_tau_residue"] = {"tau_star": [float(tau_star.real), float(tau_star.imag)],
    "residue_norm_g=f": float(np.linalg.norm(r_f)), "residue_norm_generic_tangent_g": float(np.linalg.norm(r_g)),
    "radius_independence": float(np.linalg.norm(r_g - r_g2)),
    "residue_direction_dist_to_span": float(np.linalg.norm(r_g - Gq @ (Gq.conj().T @ r_g)) / np.linalg.norm(r_g))}

# ---- 6
signs = []; logabs = []
for trial in range(12):
    l = random_pure(rng); l = l/np.linalg.norm(l)
    ff = random_pure(rng); ff = ff/np.linalg.norm(ff); ch = cc(ff)
    nu = l + eps*ff
    lp, r_, c = proj(nu, ch, want_resid=True)
    Pp = tangent_projector(lp, ch)
    Tf, _ = tangent_basis(ff); Tl, _ = tangent_basis(lp)
    cs = sum(c[a]*GAM[a] for a in range(11))
    A = Tl.conj().T @ (Pp @ (eps*Tf))                 # complex-linear part
    Bm = Tl.conj().T @ (Pp @ (cs @ (CI @ np.conj(Tf))))  # antilinear part: d chi = C^-1 conj(df)
    J = np.block([[A, Bm], [np.conj(Bm), np.conj(A)]])
    sgn, la = np.linalg.slogdet(J)
    signs.append(float(np.real(sgn))); logabs.append(float(la))
out["6_real_jacobian"] = {"signs": signs, "log_abs_det": logabs}
print(json.dumps(out, indent=1))
