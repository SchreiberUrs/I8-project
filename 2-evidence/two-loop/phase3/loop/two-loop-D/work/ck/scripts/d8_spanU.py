"""Track D, D8.3 mechanism: which K-line columns lie in span(U) (the 23 zero-mode columns at lambda(t0), lbar(s)) and so
drop out of every saturated (omega-free) sector in which they occupy one row.  Tested at a contour point (C0012 contourize,
nslots = 5, kinematics seed 4711) for r-slots a = 0, 1:  V_e, (A_a g V), (A'_a g V), ((A - A')_a g V), (u.d)V, Y, W,
with line e = k0 shifted off shell (d8_kword.offshell; OFFSHELL=0 for C's all-null cut), and delta2(r_0, r_1) = div_cone of CK's b2 rows (d8_div2.cone_div), the r^2 part of b - b^dagger.
python3 -B d8_spanU.py [s t0]"""
import os as _os, sys, json, time
sys.path.insert(0, _os.getcwd())
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0004_bghost import P, inv, c_term, rat
import C0004_ckb as CK
from C0005_bcheck import XPoint
from C0005_bb import b1a as K_b1a, deriv_interp, b0_vec_at
from C0012_sorders import contourize
import d8_div2 as DV


def rk(cols):
    return nmod_mat([[int(c[i]) % P for c in cols] for i in range(32)], P).rank()


if __name__ == '__main__':
    s = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    t0 = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st = L.Setup()
    if _os.environ.get('GENERIC', '0') != '1':          # GENERIC=1: C0008's generic lbar (Pin image), no contour chart
        contourize(st, s, 5)
    if _os.environ.get('OFFSHELL', '1') == '1':
        from d8_kword import offshell
        out_ke2 = offshell(st, 0)
    else:
        out_ke2 = 0
    lam = st.lam(t0); lb = st.lb
    U = [(u[0] + t0 * u[1]) % P for u in st.Upar]
    rU = rk(U)
    out = {'prime': P, 's': s, 't0': t0, 'rank_U': rU, 'k_e^2': out_ke2}
    slots = [st.rbasis[a] for a in range(5)]
    pt = XPoint(lam, lb, slots, st.k_low[0])
    N, eta = b0_vec_at(lam, pt.Ml, pt.k); V = N * inv(eta) % P
    gV = (-pt.CGk).dot(V) % P
    anti = lambda X: (X - X.T) * inv(2) % P
    for si in (0, 1):
        Am, um = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [si]))
        A1, u1 = (-Am) % P, (-um) % P
        A1p = c_term(pt, K_b1a, 1, [si]) % P
        dV = deriv_interp(lam, u1, pt.Ml, pt.k)
        vecs = {'V_e': V, 'AgV_CK': anti(A1).dot(gV) % P, 'AgV_BG': anti(A1p).dot(gV) % P,
                'dAgV': anti((A1 - A1p) % P).dot(gV) % P, 'u_dV': dV, 'W_CK': (2 * anti(A1).dot(gV) + dV) % P}
        out['slot%d' % si] = {k: dict(in_spanU=(rk(U + [v]) == rU), nonzero=int(np.count_nonzero(v % P))) for k, v in vecs.items()}
        print(si, out['slot%d' % si], flush=True)
    t1 = time.time()
    w = pt.w % P
    S1 = DV.choose_S(w, DV.PAIRS); I1 = DV.choose_I(np.stack([w[i, j] for (i, j) in S1], axis=1), list(range(32)))
    d2, ok = DV.cone_div(DV.field_b2, lam, lb, slots[:2], st.k_low[0], 3, 6, S1, I1)
    out['delta2_slots01'] = dict(in_spanU=(rk(U + [d2]) == rU), nonzero=int(np.count_nonzero(d2)), tangent=ok,
                                 kappa=int(pt.lam.dot((-pt.CGk) % P).dot(d2) % P), seconds=round(time.time() - t1, 1))
    print('delta2', out['delta2_slots01'], flush=True)
    json.dump(out, open(_os.environ.get('OUT', 'd8_spanU-s%d-t%d%s.json' % (s, t0, '-generic' if _os.environ.get('GENERIC', '0') == '1' else '')), 'w'), indent=1)
