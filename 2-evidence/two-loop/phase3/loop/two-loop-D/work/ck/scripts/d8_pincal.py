"""Track D, D8.3 calibration: C's own Lambda-word S-side values (C0012_sorders.value, unchanged) on the same contour lines,
with and without C0012's PIN option, so that the K-word s-orders of d8_kword5/6 are read on the same scale.
SECTORS env (default m4,E1); PIN env 0/1; t0 = 5.  python3 -B d8_pincal.py"""
import os as _os, sys, json, time
sys.path.insert(0, _os.getcwd())
import numpy as np
import C0012_sorders as CS
from C0011_contour import ratfit
from C0004_bghost import P
if __name__ == '__main__':
    t0_ = time.time()
    rng = np.random.default_rng(4321)
    u = {j: rng.integers(0, P, 32) for j in range(5)}
    out = {'prime': P, 'pin': _os.environ.get('PIN', '0')}
    for sec in _os.environ.get('SECTORS', 'm4,E1').split(','):
        ss = list(range(1, 23))
        vals = [CS.value(sec, s, 5, u) for s in ss]
        out[sec + '_t5'] = ratfit(ss, vals)
        print(sec, out['pin'], out[sec + '_t5'], round(time.time() - t0_, 1), flush=True)
    json.dump(out, open(_os.environ.get('OUT', 'd8_pincal-pin%s.json' % out['pin']), 'w'), indent=1, default=str)
