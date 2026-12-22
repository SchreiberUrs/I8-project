"""C12.1/audit follow-up (track C): the PHYSICAL (5,1) family E1Theta(jx) on the pinned contour, with the actual
regulator row Theta_c = (r theta) and the actual theta-integrals (C0009_e1theta, Lambda mode), not a generic stand-in.
Slots: 5 operator r's + the Theta slot (A6, 6 directions of K(s)); 16 eps + the pin r.d_lbar tbar.  Pinned channel
k = 16 (q_theta = 22 - m - k = 1): parity-allowed.  Value G(t0, s) = Omega_E1Theta * F(s) / det B (no volume factor t^4),
rational in s; order at s = 0 (flat); coordinate order = flat + 6."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ.setdefault('A6', '0,1,2,3,4,5')
_os.environ.setdefault('PIN', '1')
import numpy as np
from C0004_bghost import P, inv
from C0009_e1theta import E1T, A6
from C0012_sorders import contourize, detB
from C0012_denoms import ratfit_full


def value(s, t0, jx):
    st = E1T(Aprime=A6[:5])
    F = contourize(st, s, 6)
    v, _ = st.omega_theta(t0, jx=jx)
    return int(v * F % P * inv(detB(st, t0)) % P)


if __name__ == '__main__':
    t00 = time.time()
    if len(sys.argv) > 2 and sys.argv[2] == 'time':
        print('E1Theta value', value(3, 5, 1), 'seconds', round(time.time() - t00, 1)); sys.exit(0)
    ss = list(range(1, int(_os.environ.get('NSV', '22')) + 1))
    jxs = tuple(int(x) for x in _os.environ.get('JXS', '1').split(','))
    T0S = tuple(int(x) for x in _os.environ.get('T0S', '5').split(','))
    out = dict(prime=P, family='E1Theta', pinned=True, s_values=ss, fits={})
    for jx in jxs:
        for t0 in T0S:
            vals = [value(s, t0, jx) for s in ss]
            f = ratfit_full(ss, vals)
            out['fits']['jx%d_t%d' % (jx, t0)] = dict(f, values=vals)
            print('E1Theta jx', jx, 't0', t0, {k: f.get(k) for k in ('degN', 'degD', 'order_at_0')}, round(time.time() - t00, 1), flush=True)
    json.dump(out, open('C0012-e1theta-sorders%s.json' % _os.environ.get('OUTSUF', ''), 'w'), indent=1)
