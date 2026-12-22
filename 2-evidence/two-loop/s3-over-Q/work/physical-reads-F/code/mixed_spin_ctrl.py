from fractions import Fraction as F
import mixed_spin as M
from fr_common import im
from k_read import plus
from robust_jk import Y_lift
def ctrl(h, xvec, p, label):
    Lu = plus(*[(v, im.include('m', h, xvec, 1 << k)) for k, v in xvec.items()])
    hfull = {}
    for (a, b), v in ((k[1], v) for k, v in Lu.items()):
        hfull[(a, b)] = hfull.get((a, b), 0) + v
        if a != b: hfull[(b, a)] = hfull.get((b, a), 0) + v
    IY = Y_lift(p); C = {k[1]: v for k, v in IY.items() if k[0] == 'C'}
    flux = M.q2_flux(hfull, M.lab.formwed_vec(p, C), {0: 1})
    xs = {5 + k: v for k, v in xvec.items()}; xp = sum(v * p.get(k, 0) for k, v in xvec.items())
    hp = {a: h.get(a, 0) + p.get(a, 0) for a in range(5)}; hp = {a: v for a, v in hp.items() if v}
    tgt = plus(*[(v, im.include('g', hp, {4: xp}, (1 << k) | 48)) for k, v in xvec.items()], (1, im.include('m', hp, {4: -4 * xp * xp}, 15)))
    I2 = {}
    for a, va in xs.items():
        for b, vb in xs.items():
            if a <= b: I2[('H', (a, b))] = va * vb
    DI2 = im.differential(hp, I2)
    P_t = {k: v for k, v in tgt.items() if k[0] == 'P'}; P_D = {k: v for k, v in DI2.items() if k[0] == 'P'}
    KH_t = {k: v for k, v in tgt.items() if k[0] == 'KH'}; KH_D = {k: v for k, v in DI2.items() if k[0] == 'KH'}
    print(label, '| flux term entries', len(flux), '| D(I2) alone equals target P-row:', P_D == P_t,
          '| with flux sign flipped:', plus((-1, flux), (1, P_D)) == P_t, '| KH row I1l2 == D(I2):', KH_t == KH_D, flush=True)
ctrl({0: 1}, {1: F(1)}, {1: -1, 2: -1, 3: -1}, 'packet B')
ctrl({1: 1}, {0: F(1), 2: F(2)}, {0: -1, 2: -1, 3: -1}, 'packet C')
