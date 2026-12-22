"""C13.1 (track C): is the smoothed b0 coefficient differentiable at the Cartan point?  (sampled, reading R, bosonic part)
S(t) = < b0-coefficient at the translated point >, t = h e^{i phi} around the Cartan point e0 (phi = 2 pi k / 8).
With common random numbers, D(h, phi) = (S(h e^{i phi}) - S(t0)) / h, t0 = 1e-9.  Differentiable at the Cartan point
<=> D(h, phi) -> a e^{i phi} + b e^{-i phi} with h-independent a, b (only the harmonics +-1).  A kink or a t-bar/t type
term shows up as other harmonics, or as h-dependence of the +-1 harmonics."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import b0_coef, flow, sample_f, lam, bar
N = int(_os.environ.get('NSAMP', '300')); eps = 0.3
rng = np.random.default_rng(17)
fs = [sample_f(rng) for _ in range(N)]
ub = rng.normal(size=(11, 32)) + 1j * rng.normal(size=(11, 32))
def S(t):
    l = lam(t)
    return np.array([np.sum(b0_coef(lp, bar(lp)) * ub) for lp in (flow(l, bar(f), f, eps, 1.0) for f in fs)])
s0 = S(1e-9)
out = []
for h in (1e-2, 1e-3, 1e-4):
    Ds = []
    for k in range(8):
        Ds.append((S(h * np.exp(2j * np.pi * k / 8)) - s0) / h)
    Ds = np.array(Ds)                        # [phi, sample]
    m = Ds.mean(axis=1)
    harm = np.fft.fft(m) / 8                 # harmonic n -> coefficient of e^{-i n phi} ... index n
    se = np.std(Ds, axis=1).max() / np.sqrt(N)
    r = dict(h=h, harmonics_abs=[float(abs(x)) for x in harm], se_per_phi=float(se))
    out.append(r); print(r, flush=True)
json.dump(dict(N=N, eps=eps, results=out), open('C0013-ck37-smooth.json', 'w'), indent=1)
