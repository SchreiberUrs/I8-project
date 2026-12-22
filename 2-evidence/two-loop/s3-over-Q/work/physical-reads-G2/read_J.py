"""G2 read of J: CS coefficient in component-ghost units on three gamma inputs.
Derived here; compared with stage 9 table only afterwards."""
from fractions import Fraction as F
from itertools import permutations
import g2common as g
import insertion_map as im      # primitive: lifts only

legs = [  # (holomorphic momentum, gamma polarization covector, spectator mask)
    ({0: 1}, {2: 1}, 10),
    ({1: 1}, {3: 1}, 5),
    ({0: -1, 1: -1}, {4: 1}, 48),
]
# 1. bosonic projections of the unit-ghost lifts (primitive)
Cs = []
for h, pol, mask in legs:
    H, C = im.physical('g', h, pol, mask)
    assert not H
    Cs.append(C)
print('C lifts (raised 3-vectors):', Cs)

# 2. physical +C^dC^dC/6, polarized: coefficient of eps1 eps2 eps3
def cs_pol(Cs, ps):
    tot = {}
    for a, b, c in permutations(range(3)):
        dCb = g.wedge(g.vec(ps[b]), Cs[b]); dCc = g.wedge(g.vec(ps[c]), Cs[c])
        w = g.wedge(g.wedge(Cs[a], dCb), dCc)
        for k, v in w.items(): tot[k] = tot.get(k, 0) + F(v, 6)
    return {k: v for k, v in tot.items() if v}
ps = [h for h, _, _ in legs]
cs = cs_pol(Cs, ps)
cs_mv = cs.get(g.TOP, 0)                       # multivector coefficient on e1..e5 f1..f5 t
cs_form = g.lower_multivector(cs).get(g.TOP, 0)  # lowered 11-form on dx^0..dx^10
print('CS polarized: multivector orientation', cs_mv, ' lowered-form orientation', cs_form)

# 3. positive local J kernel, polarized, no spectators: (1/6) sum_perm eps(g_a, p_b, g_b, p_c, g_c)
def eps5(vs):
    tot = 0
    from itertools import product
    for idx in product(range(5), repeat=5):
        s = g.perm_sign(idx)
        if s:
            pr = 1
            for v, i in zip(vs, idx): pr *= v.get(i, 0)
            tot += s*pr
    return tot
gams = [pol for _, pol, _ in legs]
Jpol = sum(F(eps5([gams[a], ps[b], gams[b], ps[c], gams[c]]), 6) for a, b, c in permutations(range(3)))
Jker = eps5([gams[0], ps[1], gams[1], ps[2], gams[2]])
print('J polarized', Jpol, ' single kernel eps(g1,p2,g2,p3,g3)', Jker)

# 4. spectator wedge sign of masks in leg order (b1..b5,t = bits 0..5)
def mask_wedge(masks):
    seq = []
    for m in masks: seq += [i for i in range(6) if m >> i & 1]
    return g.perm_sign(seq)
sw = mask_wedge([m for _, _, m in legs])
print('spectator wedge', sw)
for conv, val in (('multivector', cs_mv), ('form', cs_form)):
    J = F(val) / (Jpol*sw)
    print(conv, ': J =', J, ' U = J s_g^3/v =', J*F(-1, 8)**3/F(-1, 64))

# 5. all six orderings of the physical inputs (stage-9 claim) and a gauge control
for perm in permutations(range(3)):
    c2 = cs_pol([Cs[i] for i in perm], [ps[i] for i in perm]).get(g.TOP, 0)
    assert c2 == cs_mv
p0 = dict(ps[0]); Jg = sum(F(eps5([[p0, gams[1], gams[2]][a], ps[b], [p0, gams[1], gams[2]][b], ps[c], [p0, gams[1], gams[2]][c]]), 6) for a, b, c in permutations(range(3)))
print('J with first potential replaced by its momentum (control):', Jg)

# 6. source-cancelling combination Y at p=-e1-e2 (stage 8 (1)): own sum of primitive lifts
p = {0: -1, 1: -1}
tot = im.include('g', p, {4: 1}, 48)
terms = [(1, tot)]
for j in range(4):
    c = 4*(-1)**(j+1)*p.get(j, 0)
    if c: terms.append((c, im.include('m', p, {4: 1}, 15 ^ (1 << j))))
terms.append((F(-1, 2), im.include('n', p, 1, 0)))
Y = {}
for c, st in terms:
    for k, v in st.items(): Y[k] = Y.get(k, 0) + c*v
Y = {k: v for k, v in Y.items() if v}
print('I1 Y blocks:', sorted({k[0] for k in Y}), ' entries:', {k: v for k, v in Y.items()})
src = {k: v for k, v in tot.items() if k[0].startswith('K')}
print('KP entries on gamma(e5,48) alone:', len(src))
