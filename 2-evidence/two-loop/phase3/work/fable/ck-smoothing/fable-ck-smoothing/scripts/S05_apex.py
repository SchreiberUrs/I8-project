"""S05: auxiliary apex with lam on the Cartan locus; variation of lam' with the projection direction.
 1  lam = e0 (Cartan), f -> c f, c -> 0: lam' -> e0, and |N(lam')| / c -> nonzero constant (linear vanishing)
 2  d lam' under chi -> chi + d chi (d chi tangent at chi): equals P(lam',chi) (c-slash d chi)
 3  lam = 0 (apex): lam' = eps f exactly
"""
import numpy as np, json, sys
from cliff11 import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261121
rng = np.random.default_rng(seed); out = {"seed": seed}
e0 = fock(0); eps = 0.5
f = random_pure(rng); f /= np.linalg.norm(f); chi = cc(f)
rows = []
for c in (1e-1, 1e-2, 1e-3, 1e-4):
    lp = proj(e0 + c*eps*f, cc(c*f))
    rows.append([c, float(np.linalg.norm(lp - e0)/c), float(np.linalg.norm(two(lp))/c)])
out["1_cols"] = "c, |lam'-e0|/c, |N(lam')|/c"; out["1_rows"] = rows
lam = random_pure(rng); lam /= np.linalg.norm(lam); nu = lam + eps*f
lp, r_, cvec = proj(nu, chi, want_resid=True)
Tchi, _ = tangent_basis(chi); dchi = Tchi @ (rng.normal(size=23) + 1j*rng.normal(size=23)); dchi /= np.linalg.norm(dchi)
d = 1e-6
def chi_curve(s):               # a curve of pure spinors through chi with velocity dchi (project along a fixed generic direction)
    return proj(chi + s*dchi, cc(random_pure(np.random.default_rng(5))))
num = (proj(nu, chi_curve(d)) - proj(nu, chi_curve(-d)))/(2*d)
cs = sum(cvec[a]*GAM[a] for a in range(11))
dchi_eff = (chi_curve(d) - chi_curve(-d))/(2*d)
pred = tangent_projector(lp, chi) @ (cs @ dchi_eff)
out["2_dlam'_dchi_rel_err"] = float(np.linalg.norm(num - pred)/np.linalg.norm(num))
out["3_apex"] = float(np.linalg.norm(proj(eps*f, chi) - eps*f))
print(json.dumps(out, indent=1))
