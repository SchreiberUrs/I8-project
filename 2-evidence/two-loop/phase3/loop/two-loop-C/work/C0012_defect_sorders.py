"""C12.1 (track C): s-order at the conjugate face of a DEFECT family, on the contour, pinned.

Family: the (5,1) surplus families S1 (+ S2, S3 optional) of C0010_surplus (m = 5 operator r's, one regulator row Theta,
one defect).  The theta-factor (defect functionals w and the Theta row) does not depend on lbar, so for the s-order
the defect rows are replaced by fixed generic rows (t- and s-independent); all lbar-dependence (operator columns,
b1a 2-forms, the eps-Berezin with the pin r.d_lbar tbar) is exact.  Value at fixed t0, rational in s, order at 0.
Compares with the zero-defect families at the same m (E1: flat -4)."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ.setdefault('A6', '0,1,2,3,4,5')
_os.environ.setdefault('PIN', '1')
import numpy as np
import C0008_localized as L
from C0004_bghost import P, inv
import C0010_surplus as SU
from C0012_sorders import contourize, detB
from C0011_contour import ratfit

rng = np.random.default_rng(2024)
_W = {}


def fake_wrow(df, k, K, o):
    key = (k, int(np.sum(K) % P), o)
    if key not in _W:
        _W[key] = rng.integers(0, P, 32)
    return _W[key]


class FakeDefect:
    def __init__(self, *a, **k):
        pass


SU.wrow = fake_wrow
SU.FastDefect = FakeDefect


def value(fams, s, t0):
    st = SU.Surplus(Aprime=(0, 1, 2, 3, 4))
    F = contourize(st, s, 6)                       # 5 operator slots + Theta slot; 16 eps + pin
    st.theta_row = lambda c: np.zeros(32, dtype=np.int64)
    v, _ = st.omega_surplus(t0, fams=fams)
    return v * F % P * inv(detB(st, t0)) % P


if __name__ == '__main__':
    t00 = time.time()
    fams = tuple(_os.environ.get('FAMS', 'S1').split(','))
    ss = list(range(1, int(_os.environ.get('NSV', '22')) + 1))
    res = {}
    for t0 in (5, 7):
        vals = [value(fams, s, t0) for s in ss]
        res['t%d' % t0] = ratfit(ss, vals)
        print(fams, 't0', t0, res['t%d' % t0], round(time.time() - t00, 1), flush=True)
    json.dump(dict(prime=P, fams=list(fams), pinned=True, fits=res), open('C0012-defect-sorders-%s%s.json' % ('-'.join(fams), L.H.SUF), 'w'), indent=1)
