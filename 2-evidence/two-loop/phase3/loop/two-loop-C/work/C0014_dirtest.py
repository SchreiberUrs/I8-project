"""C14.1 (track C): high-statistics test of the direction dependence at the Cartan point of smoothed derivative terms.
Delta = V_eps(e0 + t e7) - V_eps(e0 + t e11) at t = 1e-6 (paired, same auxiliary samples), with V_eps = < P(l, fb) v(l') >.
Operators: 'lor' (a regular Lorentz field: control of the mechanism) and 'b1N' (exact CK b1 N-term).  Also the averaged
projector <P(l, fb)> on both lines.  Reported: |mean Delta|, its standard error, and a 10-batch spread (heavy tails: the
poles of P(l, fb) in fb are simple, integrable, with log-divergent variance).  SAMPLED."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import flow, sample_f, bar, projector
from C0014_deriv import v_b1N, lam_k, GG, fibre_part, sample_f_haar
N = int(_os.environ.get('NSAMP', '2000')); op = _os.environ.get('OP', 'lor'); eps = 0.3; t = 1e-6
rng = np.random.default_rng(1402)
r0s = [rng.normal(size=32) + 1j * rng.normal(size=32) for _ in range(2)]
p = rng.normal(size=11) + 1j * rng.normal(size=11)
wlor = rng.normal(size=(11, 11)); wlor = wlor - wlor.T
def v(l, lb, rs):
    return np.einsum('ij,ijxy,y->x', wlor, GG, l) if op == 'lor' else v_b1N(l, lb, rs, p)
L = {k: lam_k(t, k) for k in (7, 11)}
D, A7, A11, P7, P11 = [], [], [], [], []
t00 = time.time()
for n in range(N):
    f = sample_f_haar(rng) if _os.environ.get('HAAR', '1') == '1' else sample_f(rng); fb = bar(f)
    vals = {}
    for k in (7, 11):
        l = L[k]; lp = flow(l, fb, f, eps, 1.0); lbp = bar(lp)
        Pb = projector(lbp, f)[0]
        Pl = projector(l, fb)[0]
        vals[k] = Pl.dot(v(lp, lbp, [Pb.dot(r) for r in r0s]))
        (P7 if k == 7 else P11).append(Pl)
    A7.append(vals[7]); A11.append(vals[11]); D.append(vals[7] - vals[11])
D, A7, A11 = map(np.array, (D, A7, A11))
batches = np.array([np.linalg.norm(b.mean(0)) for b in np.array_split(D, 10)])
mP7, mP11 = np.mean(P7, axis=0), np.mean(P11, axis=0)
out = dict(op=op, N=N, t=t, eps=eps,
           mean_V7=float(np.linalg.norm(A7.mean(0))), mean_V11=float(np.linalg.norm(A11.mean(0))),
           fibre_V7=float(fibre_part(A7.mean(0), 7)), fibre_V11=float(fibre_part(A11.mean(0), 11)),
           delta_norm=float(np.linalg.norm(D.mean(0))), delta_se=float(np.linalg.norm(D.std(0)) / np.sqrt(N)),
           delta_batch_norms=[float(x) for x in batches],
           delta_median_abs_per_sample=float(np.median(np.linalg.norm(D, axis=1))),
           avgP_diff_norm=float(np.linalg.norm(mP7 - mP11)), avgP7_trace=float(abs(np.trace(mP7))), avgP11_trace=float(abs(np.trace(mP11))),
           seconds=round(time.time() - t00, 1))
print(out)
out['sampler'] = 'haar' if _os.environ.get('HAAR', '1') == '1' else 'C13'
json.dump(out, open('C0014-dirtest-%s%s.json' % (op, '' if out['sampler'] == 'haar' else '-c13'), 'w'), indent=1)
