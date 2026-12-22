"""C14.1 (track C): the second b3 structure of CK (2.30), with both omegas pushed forward (leading P (x) P; the d^2 F^-1
term is NOT included), at the Cartan point e0 along e7 and e11.
  b3'' = -9 * (2/3) eta^-4 L3_{ab,cd,ef,gh} (l g^ab l)(l g^ce l) eta^{df} (l g^g_i l) (w g^{hi} w)
as a symmetric bivector M^{xy} (omega_x omega_y), with (w g^{hi} w) -> C G^h G^i (symmetrised).  L3 = antisymmetrisation
over the 4 pairs of (lb g lb)(lb g r1)(lb g r2)(lb g r3), r' = Pbar(lb', f) r0.
Leading smoothed part:  Q(l) <M(l')> Q(l)^T  (C0014_avgP: <P> -> Q).  Reported: |<M>|, the jump
|Q7 <M> Q7^T - Q11 <M> Q11^T| at t = 1e-6, and the regular control M_reg = (G l')(G l')^T.  SAMPLED (Haar-type f)."""
import os as _os, sys, json, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import G, C, CG2, S, AX, eta, two_form, flow, bar, projector, SF
from C0014_deriv import lam_k, sample_f_haar, GG
from C0014_avgP import Qorth
Sg = S.astype(complex)
low = lambda T: T * Sg[:, None] * Sg[None, :]
def M_b3(l, lb, rs):
    F = [low(two_form(lb, lb))] + [low(two_form(lb, r)) for r in rs]
    L2 = two_form(l, l)                                   # upper indices
    out = np.zeros((32, 32), dtype=complex)
    for p in itertools.permutations(range(4)):
        A, B, Cc, D = (F[p[i]] for i in range(4))
        s1 = np.sum(A * L2)                               # (ab) with (l g^ab l)
        s2 = np.einsum('cd,ef,ce,df,d->', B, Cc, L2, np.diag(np.ones(11)), Sg)   # eta^{df} with metric S
        W = np.einsum('gh,gi,i->hi', D, L2, Sg)           # (l g^g_i l) lowered i
        Mm = np.einsum('hi,hixy->xy', W, np.array([[C.dot(GG[h, i]) for i in AX] for h in AX]))
        out += SF.psign(list(p)) * s1 * s2 * Mm
    out = (out + out.T) / 2
    return out / eta(l, lb) ** 4
if __name__ == '__main__':
    N = int(_os.environ.get('NSAMP', '1500')); eps = 0.3; t = 1e-6
    rng = np.random.default_rng(1406)
    r0s = [rng.normal(size=32) + 1j * rng.normal(size=32) for _ in range(3)]
    wl = rng.normal(size=11)
    l7 = lam_k(t, 7); Q7, Q11 = Qorth(l7), Qorth(lam_k(t, 11))
    acc, accr, raw = [], [], None
    lb7 = bar(l7); raw = np.linalg.norm(M_b3(l7, lb7, [projector(lb7, l7)[0].dot(r) for r in r0s]))
    for n in range(N):
        f = sample_f_haar(rng); fb = bar(f)
        lp = flow(l7, fb, f, eps, 1.0); lbp = bar(lp); Pb = projector(lbp, f)[0]
        acc.append(M_b3(lp, lbp, [Pb.dot(r) for r in r0s]))
        v = sum(wl[a] * G[a].dot(lp) for a in AX); accr.append(np.outer(v, v))
    out = dict(N=N, t=t, unsmoothed_norm=float(raw))
    for name, A in (('b3_second', np.array(acc)), ('regular_control', np.array(accr))):
        m = A.mean(0); se = np.linalg.norm(A.std(0)) / np.sqrt(N)
        J = Q7.dot(m).dot(Q7.T) - Q11.dot(m).dot(Q11.T)
        Jse = np.linalg.norm(Q7.dot(A.std(0)).dot(Q7.T) - Q11.dot(A.std(0)).dot(Q11.T)) / np.sqrt(N)
        out[name] = dict(mean_norm=float(np.linalg.norm(m)), mean_se=float(se), jump=float(np.linalg.norm(J)), jump_se=float(Jse),
                         leading_norm=float(np.linalg.norm(Q7.dot(m).dot(Q7.T))))
        print(name, out[name], flush=True)
    json.dump(out, open('C0014-b3.json', 'w'), indent=1)
