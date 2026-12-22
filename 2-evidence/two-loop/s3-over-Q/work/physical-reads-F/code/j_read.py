"""J: own read of +C^F^F/6 on the lifts of three gamma inputs (stage-9 packet), own J kernel and spectator sign."""
from fractions import Fraction as F
from itertools import permutations
from fr_common import im, perm_sign
from forms import wedge, lower_form, covector, top
def plus(*terms):
    out = {}
    for c, d in terms:
        for k, v in d.items(): out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}
h1, h2 = {0: 1}, {1: 1}; h3 = {0: -1, 1: -1}
L1 = im.include('g', h1, {2: 1}, 10)     # gamma = e3 (index 2), spectators b2 b4
L2 = im.include('g', h2, {3: 1}, 5)      # gamma = e4, spectators b1 b3
Lg3 = im.include('g', h3, {4: 1}, 48)    # gamma = e5, spectators b5 t
print('L1', L1); print('L2', L2); print('raw gamma3 lift blocks', sorted({k[0] for k in Lg3}), 'C part', {k: v for k, v in Lg3.items() if k[0] == 'C'})
# Y combination (stage 8 eq (1)) at p = h3: gamma(e5,48) + sum_j 4(-1)^(j+1) p_j mu(f5, 15^2^j) - nu(1,0)/2
terms = [(1, Lg3)]
for j in range(4):
    pj = h3.get(j, 0)
    if pj: terms.append((4 * (-1) ** (j + 1) * pj, im.include('m', h3, {4: 1}, 15 ^ (1 << j))))
terms.append((F(-1, 2), im.include('n', h3, F(1), 0)))
IY = plus(*terms)
print('I1 Y =', IY)
# physical C of each leg, lowered, with momenta (formal exponentials: d -> p)
Cs = [lower_form({k[1]: v for k, v in L.items() if k[0] == 'C'}) for L in (L1, L2, IY)]
ps = [covector(h) for h in (h1, h2, h3)]
# + (1/6) C ^ dC ^ dC, polarized over three distinct legs: (1/6) sum over orderings
cs = F(0)
for a, b, c in permutations(range(3)):
    cs += F(1, 6) * top(wedge(Cs[a], wedge(ps[b], Cs[b]), wedge(ps[c], Cs[c])))
print('polarized +CFF/6 in coordinate orientation e1..e5 f1..f5 t :', cs)
# J kernel eps^{ijklm} g1_i (p2)_j g2_k (p3)_l g3_m, eps_{01234}=+1, holomorphic components as given
g = [{2: 1}, {3: 1}, {4: 1}]; hs = [h1, h2, h3]
def jker(order):
    a, b, c = order; val = 0
    for i in g[a]:
        for j in hs[b]:
            for k in g[b]:
                for l in hs[c]:
                    for m in g[c]:
                        val += perm_sign([i, j, k, l, m]) * g[a][i] * hs[b][j] * g[b][k] * hs[c][l] * g[c][m]
    return F(val)
print('J kernel on ordered (1,2,3):', jker((0, 1, 2)), ' all orderings:', [jker(o) for o in permutations(range(3))])
masks = [10, 5, 48]
seq = [i for m in masks for i in range(6) if m >> i & 1]
print('spectator wedge sign of masks 10,5,48 in order:', perm_sign(seq))
print('=> J (unit-ghost CS coefficient) =', cs / (jker((0, 1, 2)) * perm_sign(seq)))
