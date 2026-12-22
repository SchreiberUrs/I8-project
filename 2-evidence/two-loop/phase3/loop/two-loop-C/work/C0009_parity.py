"""C9.2 (track C): the theta-parity selection rule, checked on the actual objects.

Rule (proved in REPORT-C-0009): every b-term is Grassmann-odd and every R-term even, so in any pattern the number of
operator D's n_D satisfies n_D + m = 1 mod 2 (m = integrand r's).  After the r-Berezin, the c-number chain consists of
23 U-rows, n_D D-rows, n_Theta = K - m regulator theta-rows and the five fields (four odd legs, Lambda even): its parity
is 23 + n_D + n_Theta = K mod 2, and the supertrace of an odd operator vanishes.  Hence for even Lambda (the physical
ghost-number-2 gauge parameter) Omega o Q^(23-K) = 0 identically for odd K; in particular Omega o Q^18 = 0.
Checks (one t-point each): (4,Theta): int Psi4..Psi1 Lambda (y.theta) = 0;  E1: I^{(j)}(D_v) = 0 for even Lambda;
and both nonzero for an odd Lambda with two theta-insertions (the zeros are parity; an odd Lambda without
insertions vanishes also by the SUSY selection rule: five q-vacua need >= 3 extra theta-insertions).
"""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0009_e1 import E1, VERT_CHAIN
from C0008_localized import unit
from C0004_bghost import P

st = E1()
rng = np.random.default_rng(5)
out = {}
def odd2_fields(t):
    # odd Lambda with two theta-insertions: (w.lam)^2 (y1.th)(y2.th) E(theta)  (E odd)
    base = st.base_fields(t, 'Lambda')
    idx = VERT_CHAIN.index(st.lamv)
    lam = st.lam(t)
    c, rows, M = st.leg32(st.lamv, st.lam_star)
    wl = int(np.dot(st.w.astype(object), lam.astype(object)) % P)
    base[idx] = [(c * wl % P * wl % P, [st.y[0] % P, st.y[1] % P] + list(rows), M)]
    return base


for mode in ('Lambda', 'Lambda_odd2'):
    for t in (3, 5):
        base = st.base_fields(t, mode) if mode == 'Lambda' else odd2_fields(t)
        y = rng.integers(0, P, 32)
        withrow = list(base) + [[(1, [y], np.zeros((32, 32), dtype=np.int64))]]
        I_theta_row = st.integrate(withrow)
        v = rng.integers(0, P, 32)
        I_e1 = {}
        for j in range(5):
            f = list(base); idx = VERT_CHAIN.index(j)
            f[idx] = st.dfield(base[idx], j, v)
            I_e1[j] = st.integrate(f)
        I0 = st.integrate(base)
        out['%s_t%d' % (mode, t)] = dict(I_plain=I0, I_with_Theta_row=I_theta_row, I_E1=I_e1)
        print(mode, t, out['%s_t%d' % (mode, t)], flush=True)
json.dump(dict(prime=P, checks=out), open('C0009-parity%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
