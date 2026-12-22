"""(ii) partial re-derivations: (a) the twelve KP entries of the raw gamma lift and their cancellation in Y;
(b) Einstein (KH) row of eq. (2) for two metric packets with I2 = 0: Q2(I1u,I1v)|_KH = I1 l2(u,v)|_KH."""
import random
import numpy as np
from fractions import Fraction as F
from fr_common import im, vec, zeros, N
from eh_cubic import eh_density
from k_read import plus
# (a)
h5 = {i: -1 for i in range(4)}
raw = im.include('g', h5, {4: 1}, 48)
kp = {k: v for k, v in raw.items() if k[0] == 'KP'}
print('(a) raw gamma(e5, b5 t) lift at h5: blocks', sorted({k[0] for k in raw}), '; number of KP entries', len(kp))
from itertools import combinations
exp = {}
for i, j in combinations(range(4), 2):
    m = (1 << i) | (1 << j)
    exp[('KP', (j, m))] = F(4); exp[('KP', (i, m))] = F(-4)
print('    KP(e_j,e^{ij})=+4, KP(e_i,e^{ij})=-4 for i<j (stage 7):', {k: v for k, v in kp.items()} == exp)
rest = plus(*[(4 * (-1) ** (j + 1) * h5[j], im.include('m', h5, {4: 1}, 15 ^ (1 << j))) for j in range(4)], (F(-1, 2), im.include('n', h5, F(1), 0)))
kp_rest = {k: v for k, v in rest.items() if k[0] == 'KP'}
print('    added mu and nu summands carry exactly the opposite KP:', all(kp_rest.get(k, 0) == -v for k, v in kp.items()) and len(kp_rest) == len(kp))
# (b)
def Hmat(Hd):
    M = zeros(N, N)
    for (a, b), v in Hd.items():
        M[a, b] += F(v)
        if a != b: M[b, a] += F(v)
    return M
random.seed(5)
def case(xi, hi, xj, hj):
    Li = im.include('m', hi, xi, sum(1 << k for k in xi)); Lj = im.include('m', hj, xj, sum(1 << k for k in xj))
    # single-axis polarizations here: spectator = b_k with x = f_k
    assert set(t for t, _ in Li) == {'H'} and set(t for t, _ in Lj) == {'H'}
    Zij = sum(v * hj.get(k, 0) for k, v in xi.items()); Zji = sum(v * hi.get(k, 0) for k, v in xj.items())
    br = {}
    for k, v in xj.items(): br[k] = br.get(k, 0) + Zij * v
    for k, v in xi.items(): br[k] = br.get(k, 0) - Zji * v
    br = {k: F(v) for k, v in br.items() if v}
    hs = {a: hi.get(a, 0) + hj.get(a, 0) for a in range(5)}; hs = {a: v for a, v in hs.items() if v}
    (ki,), (kj,) = list(xi), list(xj)
    mask = (1 << ki) | (1 << kj)
    sgn = 1 if ki < kj else -1           # theta(x_i) theta(x_j) = sgn * b_min b_max
    L2 = {k: sgn * v for k, v in im.include('m', hs, br, mask).items()}
    ratios = set()
    for t in range(4):
        Ht = {}
        for a in range(N):
            for b in range(a, N):
                if random.random() < 0.3: Ht[(a, b)] = F(random.randint(-2, 2))
        cur = eh_density([(vec(hi), Hmat({k[1]: v for k, v in Li.items()})), (vec(hj), Hmat({k[1]: v for k, v in Lj.items()})),
                          (vec({a: -v for a, v in hs.items()}), Hmat(Ht))])
        lift = sum(v * Ht.get(k[1], 0) for k, v in L2.items() if k[0] == 'KH')
        ratios.add((cur / lift) if lift else ('zero lift', cur))
    print('(b) x_i=%s h_i=%s x_j=%s h_j=%s bracket=%s: Einstein current / I1(bracket) KH-row on 4 random test metrics:' % (xi, hi, xj, hj, br), ratios, flush=True)
case({2: 1}, {0: 1}, {3: 1}, {2: 1})
case({1: 1}, {0: 1, 2: 1}, {0: 1}, {1: 1, 3: -1})
