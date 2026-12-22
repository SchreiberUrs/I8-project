"""Track D, D8.3 m = 7 pinned s-scan, split: values V(s) = S_m7(t0) F(s)/det B(t0) for a range of s (PIN=1, off shell),
saved per s so that two processes can share the scan; d8_kword7_sfit.py combines them and fits (C0011 ratfit).
The first 22-point scan (d8_kword7-s-pin-off.log) found no fit: degN + degD exceeds what 22 points (19 + 3 checks) reach.
python3 -B d8_kword7_svals.py s_first s_last   (env PIN=1, T0 default 5)"""
import os as _os, sys, json, time
sys.path.insert(0, _os.getcwd())
import d8_kword7 as K7
from C0004_bghost import P, inv
from C0012_sorders import detB

if __name__ == '__main__':
    a, b = int(sys.argv[1]), int(sys.argv[2])
    t0 = int(_os.environ.get('T0', '5'))
    out = {'prime': P, 't0': t0, 'pin': _os.environ.get('PIN', '0'), 'epair': list(K7.JSET), 'vals': {}}
    fn = _os.environ.get('OUT', 'd8_kword7-svals-%d-%d.json' % (a, b))
    t_ = time.time()
    for s in range(a, b + 1):
        st, F = K7.make(s)
        v, _ = K7.S_m7(st, t0)
        out['vals'][s] = int(v * F % P * inv(detB(st, t0)) % P)
        json.dump(out, open(fn, 'w'), indent=1)
        print(s, out['vals'][s], round(time.time() - t_, 1), flush=True)
