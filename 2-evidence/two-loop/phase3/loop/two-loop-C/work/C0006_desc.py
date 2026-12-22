"""C6.2(g) (track C): the 256 q-Fock descendants c^S Psi_0 (c_j = q_{f_j}) of the q-vacuum.
Checks at fresh cone points, exactly mod P on the full 16-odd-theta Grassmann algebra:
  Q c^S Psi_0 = 0,  c^S Psi_0 != 0,  and c^S Psi_0 is a pure spinor (annihilator of dimension 16 in Cl(32) acting on
  Lambda(C^16)), i.e. of the form P(theta) exp(theta.L.theta) with P a product of linear forms;
and the algebraic facts behind the supersymmetric generating function
  Psi_eps = exp(eps^j q_{f_j}) Psi_0 = exp(1/2 sum_j kappa_j eps^j theta^{e_j}) Psi_0(theta^f + eps, theta^e):
  K restricted to the f-directions vanishes (so the q_f anticommute and eps K eps = 0).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time
import numpy as np
from flint import nmod_mat
import C0006_halfsusy11 as H
from C0006_vacclass import cone_points
import C0006_phi as F

P = H.P


def ann_dim(Psi):
    cols = [F.g_mul_gen(Psi, i) for i in range(16)] + [F.g_der(Psi, i) for i in range(16)]
    Mat = np.stack(cols, axis=1)
    rng = np.random.default_rng(5)
    R = rng.integers(0, P, (64, 1 << 16))
    comp = np.zeros((64, 32), dtype=np.int64)
    for s in range(0, 1 << 16, 2048):
        comp = (comp + (R[:, s:s + 2048].astype(np.float64).dot(Mat[s:s + 2048].astype(np.float64)) % P).astype(np.int64)) % P
    return 32 - nmod_mat(comp.tolist(), P).rank()


if __name__ == '__main__':
    t0 = time.time()
    d = json.load(open('C0006-phi%s.json' % H.SUF))
    terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
    Km = F.Kmat()
    Kff = int(np.count_nonzero(Km[np.ix_(H.FI, H.FI)] % P))
    Kee = int(np.count_nonzero(Km[np.ix_(H.EI, H.EI)] % P))
    sym = bool(np.all((Km - Km.T) % P == 0))
    print('K_ff nonzero', Kff, 'K_ee nonzero', Kee, 'K symmetric', sym, flush=True)
    out = dict(prime=P, K_ff_nonzero=Kff, K_ee_nonzero=Kee, K_symmetric=sym, states=[])
    E = np.eye(32, dtype=np.int64)
    for lam, Ss in zip(cone_points(2, 31337), [[(), (0,), (2, 5), (1, 4, 7)], [(0, 1, 2, 3), (3, 4, 5, 6, 7), tuple(range(8))]]):
        Psi0 = F.superfield(terms, lam)
        for S in Ss:
            X = Psi0.copy()
            for j in reversed(S):
                X = F.apply_q(X, E[H.FI[j]], Km)
            QX = F.apply_Q(X, lam, Km)
            r = dict(S=list(S), nonzero=int(np.count_nonzero(X)), QX_nonzero=int(np.count_nonzero(QX)),
                     annihilator_dim=ann_dim(X))
            r['pure'] = r['annihilator_dim'] == 16
            print(r, round(time.time() - t0, 1), flush=True)
            out['states'].append(r)
    json.dump(out, open('C0006-desc%s.json' % H.SUF, 'w'), indent=1)
