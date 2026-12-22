"""C12.2 (track C): the first m = 7 family on the contour, pinned: E3 = m = 4 skeleton with THREE external R1's
(vertices 1, 2, 3), S-side with a generic rank-one trilinear functional u1 (x) u2 (x) u3 in place of the theta-factor.
Slots: 7 operator r's (K(s) = R_lbar(s) cap ker of 15 eps + the pin r.d_lbar tbar), flat normalization F(s).
Value at fixed t0 (5, optionally 7) as a rational function of s; order at s = 0 (flat); coordinate order = flat + 6.
Prediction from m = 4, 5, 6 (flat -3, -4, -5): flat -6, coordinate 0 -- the first sector where the E0 residue
(b = 0) is not excluded by the count."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ['A6'] = '0,1,2,3,4,5,6'
_os.environ.setdefault('PIN', '1')
import numpy as np
import C0008_localized as L
from C0004_bghost import P, inv
from C0012_e2orders import E2
from C0012_sorders import contourize, detB
from C0011_contour import ratfit


def value(s, t0, u, jset=(1, 2, 3)):
    st = E2(Aprime=(0, 1, 2, 3, 4))
    F = contourize(st, s, 7)
    v, _ = st.s_side(t0, jset, u)
    return v * F % P * inv(detB(st, t0)) % P


if __name__ == '__main__':
    t00 = time.time()
    rng = np.random.default_rng(4321)
    u = {j: rng.integers(0, P, 32) for j in range(5)}
    if len(sys.argv) > 2 and sys.argv[2] == 'time':
        v = value(3, 5, u); print('E3 value', v, 'seconds', round(time.time() - t00, 1)); sys.exit(0)
    # degN = degD = m + 2 = 9 expected (m4: 6, E1: 7, E2: 8): ratfit needs >= 23 points; 27 leaves 5 checks
    ss = list(range(int(_os.environ.get('SSTART', '1')), int(_os.environ.get('NSV', '27')) + 1))
    res = {}
    for t0 in tuple(int(x) for x in _os.environ.get('T0S', '5').split(',')):
        vals = []
        for s in ss:
            vals.append(int(value(s, t0, u)))
            print('s', s, 't0', t0, vals[-1], round(time.time() - t00, 1), flush=True)
        res['t%d' % t0] = ratfit(ss, vals) if len(ss) >= 23 else dict(values=vals)
        res['t%d_values' % t0] = vals
        print('E3 t0', t0, res['t%d' % t0], flush=True)
    json.dump(dict(prime=P, family='E3(1,2,3)', pinned=True, s_values=ss, fits=res, seconds=round(time.time() - t00, 1)),
              open('C0012-e3orders%s%s.json' % (L.H.SUF, _os.environ.get('OUTSUF', '')), 'w'), indent=1)
