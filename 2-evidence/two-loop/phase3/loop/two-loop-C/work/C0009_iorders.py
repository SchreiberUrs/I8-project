"""C9.1(a)/C9.2 (track C): t-orders of the theta-integral (leg) factors that enter the sectors of Omega o Q^17:
plain (m=4), with one external D on field j and one regulator Theta-row ((5,1), E1-type), and with two Theta-rows
((4,2)).  Expected from the Cartan-cone vanishing of the legs: order >= 4 in every case (4 legs x O(t))."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0009_e1 import E1, VERT_CHAIN
from C0008_localized import interp_check
from C0004_bghost import P

st = E1()
rng = np.random.default_rng(11)
v = rng.integers(0, P, 32); y1 = rng.integers(0, P, 32); y2 = rng.integers(0, P, 32)
Z = np.zeros((32, 32), dtype=np.int64)
ts = list(range(2, 2 + 20))
cases = {}
for name in ['plain', 'E1Theta_j0', 'E1Theta_j1', 'E1Theta_j3', 'TwoTheta']:
    vals = {}
    for t in ts:
        base = st.base_fields(t)
        f = list(base)
        if name.startswith('E1Theta'):
            j = int(name[-1]); idx = VERT_CHAIN.index(j)
            f[idx] = st.dfield(base[idx], j, v)
            f = f + [[(1, [y1], Z)]]
        elif name == 'TwoTheta':
            f = f + [[(1, [y1, y2], Z)]]
        vals[t] = st.integrate(f)
    co, ok = interp_check(vals, ts[:16], ts[16:], 0)
    low = next((e for e, c in enumerate(co) if c), None)
    cases[name] = dict(order=low, degree=len(co) - 1, verified=ok)
    print(name, cases[name], flush=True)
json.dump(dict(prime=P, cases=cases), open('C0009-iorders%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
