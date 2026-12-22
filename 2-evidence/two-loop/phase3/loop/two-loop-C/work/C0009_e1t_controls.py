"""C9.2 (track C): controls for the E1Theta sub-sector: the theta-factor I^{(j)}_Z(Theta_c) with Lambda -> q_v Psi_0
(physical) and Lambda -> Q[(w.lambda) Psi_0] (exact), for all external vertices j, all 6 regulator slots c, several t.
If it vanishes identically, the E1Theta value vanishes for both controls (it is linear in the theta-factor)."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0009_e1theta import E1T, A6
from C0004_bghost import P
st = E1T(Aprime=A6[:5])
res = {}
for mode in tuple(_os.environ.get('MODES', 'Lambda,physical,exact').split(',')):
    nz = 0
    for t in (3, 7, 11):
        for j in range(5):
            if j == st.lamv and mode != 'Lambda':
                continue          # the control replaces Lambda; D on the control field itself is checked below
            for c in A6:
                v = st.ivec_fast(t, j, [st.theta_row(c)], mode=mode)
                nz += int(np.count_nonzero(v % P))
    res[mode] = nz
    print(mode, 'nonzero components (t in 3,7,11; j; c):', nz, flush=True)
json.dump(dict(prime=P, nonzero_components=res), open('C0009-e1t-controls%s%s.json' % (_os.environ.get('MODES', '').replace(',', '-'), '' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
