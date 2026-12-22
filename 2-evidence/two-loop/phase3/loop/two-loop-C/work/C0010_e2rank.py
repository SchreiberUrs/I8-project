"""C10.1(c) (track C): rank of the bilinear theta-factor of E2 (D_{e_Z1} on leg j1, D_{e_Z2} on leg j2), and its t-order."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
from C0009_e1theta import E1T, A6
from C0009_e1 import VERT_CHAIN
from C0008_localized import unit
from C0004_bghost import P
import C0008_localized as L
st = E1T(Aprime=A6[:5])
j1, j2 = 1, 3
out = {}
for t in (3, 7):
    base = st.base_fields(t)
    i1, i2 = VERT_CHAIN.index(j1), VERT_CHAIN.index(j2)
    M = np.zeros((32, 32), dtype=np.int64)
    d1 = [st.dfield(base[i1], j1, unit(Z)) for Z in range(32)]
    d2 = [st.dfield(base[i2], j2, unit(Z)) for Z in range(32)]
    for a in range(32):
        for b in range(32):
            f = list(base); f[i1] = d1[a]; f[i2] = d2[b]
            M[a, b] = st.integrate(f)
    out[t] = int(nmod_mat(M.tolist(), P).rank())
    print('t', t, 'rank of I[Z1,Z2]', out[t], 'nonzero', int(np.count_nonzero(M)), flush=True)
json.dump(dict(prime=P, pair=[j1, j2], rank=out), open('C0010-e2rank%s.json' % L.H.SUF, 'w'), indent=1)
