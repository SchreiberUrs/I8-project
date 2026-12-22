"""Robustness: J on a second CS packet; K_read on random off-diagonal Z (stage-8 family), my conventions."""
import random
from fractions import Fraction as F
from itertools import permutations
from fr_common import im, perm_sign
from forms import wedge, lower_form, covector, top
from k_read import curvature, X8_polarized, plus
def Y_lift(p):
    terms = [(1, im.include('g', p, {4: 1}, 48))]
    for j in range(4):
        pj = p.get(j, 0)
        if pj: terms.append((4 * (-1) ** (j + 1) * pj, im.include('m', p, {4: 1}, 15 ^ (1 << j))))
    terms.append((F(-1, 2), im.include('n', p, F(1), 0)))
    IY = plus(*terms); assert set(k[0] for k in IY) <= {'C', 'u'}, IY
    return IY
# --- J on a second packet
h1, h2 = {0: 1}, {2: 1}; h3 = {0: -1, 2: -1}
L1 = im.include('g', h1, {1: 1}, 12); L2 = im.include('g', h2, {3: 1}, 3); L3 = Y_lift(h3)
for L in (L1, L2): assert set(k[0] for k in L) == {'C'}, L
Cs = [lower_form({k[1]: v for k, v in L.items() if k[0] == 'C'}) for L in (L1, L2, L3)]
ps = [covector(h) for h in (h1, h2, h3)]
cs = sum(F(1, 6) * top(wedge(Cs[a], wedge(ps[b], Cs[b]), wedge(ps[c], Cs[c]))) for a, b, c in permutations(range(3)))
g = [{1: 1}, {3: 1}, {4: 1}]; hs = [h1, h2, h3]
ker = sum(perm_sign([i, j, k, l, m]) * g[0][i] * hs[1][j] * g[1][k] * hs[2][l] * g[2][m]
          for i in g[0] for j in hs[1] for k in g[1] for l in hs[2] for m in g[2])
spec = perm_sign([i for mk in (12, 3, 48) for i in range(6) if mk >> i & 1])
print('second CS packet: CFF/6 =', cs, 'kernel =', ker, 'spect =', spec, '-> J =', cs / (ker * spec) if ker else None)
# --- K_read on random Z
random.seed(11)
for trial in range(3):
    Z = [[0 if i == j else random.randint(-2, 2) for j in range(4)] for i in range(4)]
    hs = [{i: F(Z[i][j]) for i in range(4) if Z[i][j]} for j in range(4)]     # h_j = sum_i Z_ij e_i
    if any(not h for h in hs): continue
    p = {}
    for h in hs:
        for a, v in h.items(): p[a] = p.get(a, 0) - v
    p = {a: v for a, v in p.items() if v}
    lifts = [im.include('m', hs[j], {j: 1}, 1 << j) for j in range(4)]   # x_j = f_j, spectator b_j
    for L in lifts: assert set(k[0] for k in L) == {'H'}, L
    C = lower_form({k[1]: v for k, v in Y_lift(p).items() if k[0] == 'C'})
    Rs = [curvature(hs[j], {k[1]: v for k, v in lifts[j].items()}) for j in range(4)]
    X8, _ = X8_polarized(Rs)
    read = top(wedge(C, X8))
    import numpy as np
    dZ = round(np.linalg.det(np.array(Z, dtype=float)))
    print('Z', Z, 'det Z', dZ, '| C^X8 read', read, '| read/(detZ)^2 =', (read / dZ**2) if dZ else 'n/a', flush=True)
