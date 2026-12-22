"""Track D, D8.3: the m = 3 K-word family for b' = BG vanishes at sample points (d8_kword.py); this script tests it at
many (t, s, line, kinematic/eps seeds) together with the mutated control (line e shifted off shell by d8_kword.offshell; OFFSHELL=0: C's all-null cut), and diagnoses the mechanism:
DeltaA = A1(CK) - A1'(BG), antisymmetric part, contracted with pairs (n1, n2) annihilating only the 23 zero-mode U columns
(rank of DeltaA on Ann(U)); zero means DeltaA has a leg in span(U) at every slot, so it drops out of every saturated sector.
python3 -B d8_kword_zero.py"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.getcwd())
import numpy as np
from flint import nmod_mat
import d8_kword as K
from d8_kword import *
from C0011_contour import nullspace


def deltaA_on_annU(st, t):
    lam = st.lam(t)
    slots = [st.rbasis[a] for a in st.A]
    pt0 = XPoint(lam, st.lb, slots, st.k_low[0])
    Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
    ann = nullspace([[int(x) for x in u] for u in Ucols], 32)            # covectors n with n.U = 0 (9-dim)
    out = []
    for si, a in enumerate(st.A):
        Am, _ = CK.b1_ops(pt0, c_term(pt0, CK.b1_piece, 1, [si]))
        dA = ((-Am) - c_term(pt0, K_b1a, 1, [si])) % P
        dA = (dA - dA.T) % P
        Afull = (-Am) % P; Afull = (Afull - Afull.T) % P
        Mn = np.array([[int(n1.astype(object) @ dA.astype(object) @ n2.astype(object) % P) for n2 in ann] for n1 in ann])
        Mf = np.array([[int(n1.astype(object) @ Afull.astype(object) @ n2.astype(object) % P) for n2 in ann] for n1 in ann])
        out.append(dict(dim_annU=len(ann), rank_deltaA_on_annU=nmod_mat(Mn.tolist(), P).rank(),
                        rank_A1_on_annU=nmod_mat(Mf.tolist(), P).rank(), deltaA_nonzero=int(np.count_nonzero(dA))))
    return out


if __name__ == '__main__':
    t0_ = time.time()
    res = {'prime': P, 'samples': []}
    for (s, t, epos, oseed, eseed) in [(1, 5, 0, 4711, 99), (2, 7, 0, 4711, 99), (3, 4, 2, 4711, 99), (5, 9, 4, 4711, 99),
                                       (1, 6, 1, 1234, 77), (4, 3, 3, 1234, 77)]:
        _os.environ['OSEED'] = str(oseed); _os.environ['ESEED'] = str(eseed)
        st, F = K._make_onshell(s)
        ke2 = K.offshell(st, [0, 4, 3, 2, 1][epos]) if _os.environ.get('OFFSHELL', '1') == '1' else 0   # line e off shell
        vK, n = S_kword(st, t, 'K', epos)
        vM, _ = S_kword(st, t, 'mut', epos)
        vS, _ = S_kword(st, t, 'same', epos)
        res['samples'].append(dict(s=s, t=t, epos=epos, oseed=oseed, eseed=eseed, ke2=int(ke2), S_bBG=int(vK), S_mut=int(vM), S_same=int(vS), nterms=n))
        print(res['samples'][-1], round(time.time() - t0_, 1), flush=True)
    _os.environ['OSEED'] = '4711'; _os.environ['ESEED'] = '99'
    st, F = K._make_onshell(2)
    res['deltaA_on_annU_s2_t5'] = deltaA_on_annU(st, 5)
    print(res['deltaA_on_annU_s2_t5'], flush=True)
    json.dump(res, open(_os.environ.get('OUT', 'd8_kword_zero.json'), 'w'), indent=1)
