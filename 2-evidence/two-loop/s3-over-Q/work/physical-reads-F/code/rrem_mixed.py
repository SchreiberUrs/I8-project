"""(ii) mixed pair of eq. (2): metric packet u (x=f1, h=e2, spectator b1) and Y(p), p=-e1-e2-e3.
Stage 8: I2 = H = x(x)x, target gamma (x.p)e5 with theta(x) b5 t and mu -4(x.p)^2 f5 with mask 15.
Check the KC row (own HCC cubic from -(1/48) sqrt(g) F^2) and the KH row (D(I2) vs I1 l2)."""
import random
from fractions import Fraction as F
from itertools import permutations
from fr_common import im, dual, perm_sign
from forms import wedge, lower_form, covector
from k_read import plus
from robust_jk import Y_lift
def full4(form):
    out = {}
    for m, v in form.items():
        I = [i for i in range(11) if m >> i & 1]
        for p in permutations(range(4)):
            out[tuple(I[q] for q in p)] = perm_sign(p) * v
    return out
def hcc(Hraised, F1, F2):
    """polarized cubic of -(1/48) sqrt(g) F.F on (H, C1, C2); H raised dict {(a,b) a<=b}, F lowered forms."""
    Hf = {}
    for (a, b), v in Hraised.items():
        Hf[(a, b)] = Hf.get((a, b), 0) + F(v)
        if a != b: Hf[(b, a)] = Hf.get((b, a), 0) + F(v)
    trH = sum(v for (a, b), v in Hf.items() if b == dual(a))       # eta_ab H^ab
    f1, f2 = full4(F1), full4(F2)
    FF = sum(v * f2.get(tuple(dual(i) for i in k), 0) for k, v in f1.items())
    HFF = 0
    for (a, ap), hv in Hf.items():
        for k, v in f1.items():
            if k[0] != a: continue
            HFF += hv * v * f2.get((ap,) + tuple(dual(i) for i in k[1:]), 0)
    # sqrt(g) ~ 1 + trH/2 ; g^{ab} ~ eta - H^{ab};  F.F -> 2 F1.F2 ; H F F -> 2 sym
    return -F(1, 48) * (F(1, 2) * trH * 2 * FF - 4 * 2 * HFF) / 1
h = {1: 1}; x = {0: F(1)}; p = {0: -1, 1: -1, 2: -1}
Lu = im.include('m', h, x, 1)
assert set(t for t, _ in Lu) == {'H'}, Lu
IY = Y_lift(p)
CY = {k[1]: v for k, v in IY.items() if k[0] == 'C'}
xp = sum(v * p.get(k, 0) for k, v in x.items())
hp = {a: h.get(a, 0) + p.get(a, 0) for a in range(5)}; hp = {a: v for a, v in hp.items() if v}
# target l2(u,Y): gamma (x.p) e5 with theta(x) b5 t ; mu -4 (x.p)^2 f5 with mask 15
tgt = plus(*[(x[k], im.include('g', hp, {4: xp}, (1 << k) | 48)) for k in x],
           (1, im.include('m', hp, {4: -4 * xp * xp}, 15)))
DI2 = im.differential(hp, {('H', (5, 5)): F(1)})        # I2 = H = x (x) x, x = f1 -> raised (5,5)
random.seed(9)
from itertools import combinations
masks3 = [sum(1 << i for i in s) for s in combinations(range(11), 3)]
rat = set(); rat_h = set()
for t in range(5):
    Ct = {m: F(random.randint(-2, 2)) for m in random.sample(masks3, 25)}
    Fu = {}   # u has no C
    lhs = hcc({k[1]: v for k, v in Lu.items()}, wedge(covector(p), lower_form(CY)), wedge(covector({a: -v for a, v in hp.items()}), lower_form(Ct)))
    rhs = sum(v * Ct.get(k[1], 0) for k, v in tgt.items() if k[0] == 'KC')
    rat.add(lhs / rhs if rhs else ('rhs0', lhs))
for t in range(5):
    Ht = {(a, b): F(random.randint(-2, 2)) for a in range(11) for b in range(a, 11) if random.random() < 0.3}
    l = sum(v * Ht.get(k[1], 0) for k, v in DI2.items() if k[0] == 'KH')
    r = sum(v * Ht.get(k[1], 0) for k, v in tgt.items() if k[0] == 'KH')
    rat_h.add(r / l if l else ('l0', r))
print('KC row: own HCC current / I1(l2) KC on 5 random test 3-forms:', rat)
print('KH row: I1(l2) KH / D(I2) KH on 5 random test metrics:', rat_h)
print('target blocks:', sorted({k[0] for k in tgt}))
kcm = [k[1] for k in tgt if k[0] == 'KC']
print('target KC support (masks):', len(kcm))
rat = set()
for t in range(5):
    Ct = {m: F(random.randint(-3, 3)) for m in kcm}
    Ct.update({m: F(random.randint(-2, 2)) for m in random.sample(masks3, 10)})
    lhs = hcc({k[1]: v for k, v in Lu.items()}, wedge(covector(p), lower_form(CY)), wedge(covector({a: -v for a, v in hp.items()}), lower_form(Ct)))
    rhs = sum(v * Ct.get(k[1], 0) for k, v in tgt.items() if k[0] == 'KC')
    rat.add(lhs / rhs if rhs else ('rhs0', lhs))
print('KC row on tests supported on the target KC masks: own HCC current / I1(l2) KC =', rat)
