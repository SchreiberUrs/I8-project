"""C14.1 (track C): the f-average of the push-forward projector P(l, fb) at the original point, near the Cartan point.
Fable (REPORT-ck-smoothing sec. 5.1 E3, toy) found <P(l, fb)>_f = the Hermitian-orthogonal projector onto T_l.  If that
holds in 11D, then the averaged push-forward is direction-dependent at the Cartan point exactly as the orthogonal
projectors onto the limiting tangent spaces T_n are, a deterministic quantity.
Computed: <P(l_t, fb)> on the lines e0 + t e7 and e0 + t e11 (t = 1e-6; Haar-type sampling of f, no flow needed), its
distance to the orthogonal projector Q(l_t) onto T_l, and |Q(l_t^7) - Q(l_t^11)| (exact up to rounding) and the
sampled |<P>^7 - <P>^11|.  SAMPLED (the averages), EXACT up to rounding (the orthogonal projectors)."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import null_space
from C0013_ck37_num import bar, projector, CG, AX
from C0014_deriv import lam_k, sample_f_haar
def Qorth(l):
    T = null_space(np.stack([l.dot(CG[a]) for a in AX], axis=0))      # orthonormal basis of T_l (23)
    return T.dot(T.conj().T)
if __name__ == '__main__':
    N = int(_os.environ.get('NSAMP', '100000')); t = float(_os.environ.get('T', '1e-6'))
    rng = np.random.default_rng(1403)
    L = {k: lam_k(t, k) for k in (7, 11)}
    acc = {k: np.zeros((32, 32), dtype=complex) for k in L}; acc2 = {k: 0.0 for k in L}
    bat = {k: [] for k in L}
    t00 = time.time()
    for n in range(N):
        fb = bar(sample_f_haar(rng))
        for k, l in L.items():
            Pm = projector(l, fb)[0]
            acc[k] += Pm; acc2[k] += np.sum(abs(Pm) ** 2)
        if (n + 1) % (N // 10) == 0:
            for k in L:
                bat[k].append(acc[k] / (n + 1))
    out = dict(N=N, t=t)
    for k, l in L.items():
        m = acc[k] / N; Q = Qorth(l)
        out['line%d' % k] = dict(dist_avgP_to_orthQ=float(np.linalg.norm(m - Q)), norm_avgP=float(np.linalg.norm(m)),
                                 trace=float(abs(np.trace(m))),
                                 running_dist_to_orthQ=[float(np.linalg.norm(b - Q)) for b in bat[k]])
    out['orthQ_diff_between_lines'] = float(np.linalg.norm(Qorth(L[7]) - Qorth(L[11])))
    out['avgP_diff_between_lines'] = float(np.linalg.norm(acc[7] / N - acc[11] / N))
    out['seconds'] = round(time.time() - t00, 1)
    print(out)
    json.dump(out, open('C0014-avgP.json', 'w'), indent=1)
