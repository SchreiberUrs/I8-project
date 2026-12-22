"""C14.1 (track C): the deterministic part of the direction dependence.  V_eps = <P(l,fb) v(l')> = Q(l) <v(l')> + cov,
with <P> -> Q(l) (orthogonal projector onto T_l; C0014_avgP).  <v(l')> (no push-forward) is continuous at the Cartan
point (C13.1, C0014_deriv 'nopush'), Q(l) is not.  Reported: |<v>|, |(Q7 - Q11) <v>| at t = 1e-6, and the components of
<v> in the 2+2 swapped directions.  SAMPLED (<v>, Haar-type f), exact up to rounding (Q)."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import flow, bar, projector
from C0014_deriv import v_b1N, v_R2, lam_k, GG, sample_f_haar, fibre_part
from C0014_avgP import Qorth
N = int(_os.environ.get('NSAMP', '1500')); eps = 0.3; t = 1e-6
rng = np.random.default_rng(1404)
r0s = [rng.normal(size=32) + 1j * rng.normal(size=32) for _ in range(2)]
p = rng.normal(size=11) + 1j * rng.normal(size=11); u = rng.normal(size=11) + 1j * rng.normal(size=11)
wlor = rng.normal(size=(11, 11)); wlor = wlor - wlor.T
ops = {'lor': lambda l, lb, rs: np.einsum('ij,ijxy,y->x', wlor, GG, l), 'b1N': lambda l, lb, rs: v_b1N(l, lb, rs, p),
       'R2': lambda l, lb, rs: v_R2(l, lb, rs, u)}
l7 = lam_k(t, 7); Q7, Q11 = Qorth(l7), Qorth(lam_k(t, 11))
w, Vv = np.linalg.eigh((Q7 - Q11 + (Q7 - Q11).conj().T) / 2)
out = dict(N=N, t=t, Qdiff_eigs=[float(x) for x in w if abs(x) > 1e-6])
acc = {k: [] for k in ops}
for n in range(N):
    f = sample_f_haar(rng); fb = bar(f)
    lp = flow(l7, fb, f, eps, 1.0); lbp = bar(lp); Pb = projector(lbp, f)[0]; rs = [Pb.dot(r) for r in r0s]
    for k, fn in ops.items():
        acc[k].append(fn(lp, lbp, rs))
for k in ops:
    A = np.array(acc[k]); m = A.mean(0); se = np.linalg.norm(A.std(0)) / np.sqrt(N)
    d = (Q7 - Q11).dot(m)
    out[k] = dict(mean_v_norm=float(np.linalg.norm(m)), mean_v_se=float(se), Qdiff_times_mean_v=float(np.linalg.norm(d)),
                  Qdiff_times_mean_v_se=float(np.linalg.norm((Q7 - Q11).dot(A.std(0))) / np.sqrt(N)),
                  fibre_of_Q7_mean_v=float(fibre_part(Q7.dot(m), 7)), fibre_of_mean_v=float(fibre_part(m, 7)),
                  fibre_se=float(np.linalg.norm(Q7.dot(A.std(0))[[7, 11, 13, 14, 19, 21, 22, 25, 26, 28]]) / np.sqrt(N)))
    print(k, out[k], flush=True)
json.dump(out, open('C0014-dirpred.json', 'w'), indent=1)
