"""S03: algebraic structure behind (3.4) and degrees on C's normal line.
 1  eigenvalues of A^b_a = lam C gam^b gam_a chi - alpha delta (antisymmetric part of K), lam, chi pure:
    expect {0, +-alpha (x2), +-mu (x3)} with mu^2 = alpha^2 - c*beta ; report c
 2  rank of the residue of P at alpha=0 and at beta=0 (number of singular values that blow up)
 3  on lam(t) = e0 + t e7 with generic f: root in t of alpha(t) (a pole of lam'(t)); winding number
    (zeros - poles) of eta'(t, s=const).  The reduced pencil K0 + t K1 is singular (K1 has rank 4 on the
    quotient), so the generalised-eigenvalue root finder is skipped and no root list is written.
"""
import numpy as np, json, sys
from cliff11 import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261121
rng = np.random.default_rng(seed); out = {"seed": seed}
lam = random_pure(rng); lam /= np.linalg.norm(lam); f = random_pure(rng); f /= np.linalg.norm(f); chi = cc(f)
al = br(lam, chi); be = np.sum(two(lam) * two(chi))
K = Kmat(lam, chi); A = K - al * np.eye(11)
out["1_A_antisym_err"] = float(np.linalg.norm(A + A.T))
ev = np.linalg.eigvals(A) / al
ev = sorted(ev, key=lambda z: (round(abs(z), 6), z.real))
out["1_eigs_over_alpha"] = [[round(float(z.real), 8), round(float(z.imag), 8)] for z in ev]
mu2 = [z**2 for z in ev if abs(abs(z) - 1) > 1e-6 and abs(z) > 1e-6]
cs = [(1 - m) * al**2 / be for m in mu2]
out["1_c_from_mu2=alpha2-c*beta"] = [[round(float(c.real), 8), round(float(c.imag), 8)] for c in cs]

def secant(g, s0, s1, it=80):
    g0, g1 = g(s0), g(s1)
    for _ in range(it):
        s2 = s1 - g1 * (s1 - s0) / (g1 - g0); s0, g0, s1, g1 = s1, g1, s2, g(s2)
        if abs(g1) < 1e-14: break
    return s1
psi = cc(random_pure(rng)); v = rng.normal(size=32) + 1j*rng.normal(size=32); v /= np.linalg.norm(v)
lam_s = lambda s: proj(lam + s*v, psi)
for name, fn in (("alpha", lambda l: br(l, chi)), ("beta", lambda l: np.sum(two(l)*two(chi)))):
    s_star = secant(lambda s: fn(lam_s(s)), 0.2+0.1j, 0.22+0.13j)
    sv = np.linalg.svd(tangent_projector(lam_s(s_star + 1e-5), chi), compute_uv=False)
    out["2_sv_top6_at_%s_pole(delta=1e-5)" % name] = [float(x) for x in sv[:6]]

# 3
eps = 0.5; e0, e7 = fock(0), fock(7)
K0 = Kmat(e0 + eps*f, chi); K1 = Kmat(e7, chi)
Nchi = two(chi); u, s, vh = np.linalg.svd(Nchi); VR = vh[2:].conj().T        # 11x9, complement of the plane of chi
roots = []
for trial in range(2):
    UL, _ = np.linalg.qr(rng.normal(size=(11, 9)) + 1j*rng.normal(size=(11, 9)))
    A0 = UL.conj().T @ K0 @ VR; A1 = UL.conj().T @ K1 @ VR
    w = np.linalg.eigvals(-np.linalg.solve(A1 + 1e-300, A0)) if np.linalg.cond(A1) < 1e12 else None
    roots.append(w)
out["3_rank_K1_reduced"] = int(np.linalg.matrix_rank(K1 @ VR, tol=1e-9))
def common(r0, r1, tol=1e-6):
    return [z for z in r0 if min(abs(z - r1)) < tol * (1 + abs(z))]
if roots[0] is not None and roots[1] is not None:
    cm = common(roots[0], roots[1])
    out["3_pole_roots_t(common to two compressions)"] = [[round(float(z.real), 6), round(float(z.imag), 6)] for z in sorted(cm, key=lambda z: z.real)]
a0 = br(e0 + eps*f, chi); a1 = br(e7, chi)
out["3_alpha_root_t"] = [round(float((-a0/a1).real), 6), round(float((-a0/a1).imag), 6)]
# zeros of eta'(t) at fixed s: argument principle on growing circles, for h(t)=eta(lam'(t), lbar'(s0))
s0 = 0.3 - 0.2j
lbp = proj(cc(e0) + s0*cc(e7) + eps*chi, f)      # barred partner, translated with roles exchanged (chi<->f), holomorphic in s
out["3_lbar_prime_pure"] = float(np.linalg.norm(vec(lbp)))
def h(t): return np.sum(two(proj(e0 + t*e7 + eps*f, chi)) * two(lbp))
def winding(rad, n=4000):
    ts = rad*np.exp(2j*np.pi*np.arange(n+1)/n); vals = np.array([h(t) for t in ts])
    return float(np.sum(np.angle(vals[1:]/vals[:-1]))/(2*np.pi))
out["3_winding_of_eta'(zeros-poles)_R=0.05,50,500"] = [round(winding(r), 3) for r in (0.05, 50.0, 500.0)]
out["3_eta'_at_t=0"] = float(abs(h(0.0)))
print(json.dumps(out, indent=1))
