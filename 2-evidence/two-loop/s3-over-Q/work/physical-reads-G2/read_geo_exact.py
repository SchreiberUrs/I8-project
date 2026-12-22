"""Exact rational version of read_geo.py: find X with I - lam H = D X over Q and verify by direct multiplication."""
import time
from fractions import Fraction as F
import g2common
import insertion_map as im
t0 = time.time()
p = {1: 1}
keys = list(im.basis()) + [('K'+t, k) for t, k in im.basis()]
idx = {k: i for i, k in enumerate(keys)}
cols = [{idx[r]: F(v) for r, v in im.differential(p, {k: 1}).items()} for k in keys]
I = {idx[r]: F(v) for r, v in im.include('g', {1: 1}, {2: 1}, 57).items()}
Hk = idx[('H', (2, 2))]
# elimination keeping track of combinations: piv[r] = (vector, combo over original columns)
piv = {}
def red(v, combo):
    v = dict(v); combo = dict(combo)
    while v:
        r = max(v)
        if r not in piv: return v, combo, r
        c = v[r]; pv, pc = piv[r]
        for rr, x in pv.items():
            nv = v.get(rr, 0) - c*x
            if nv: v[rr] = nv
            else: v.pop(rr, None)
        for j, x in pc.items():
            nv = combo.get(j, 0) - c*x
            if nv: combo[j] = nv
            else: combo.pop(j, None)
    return v, combo, None
for j, col in enumerate(cols):
    v, combo, r = red(col, {j: F(1)})
    if r is not None:
        inv = 1/v[r]
        piv[r] = ({rr: x*inv for rr, x in v.items()}, {jj: x*inv for jj, x in combo.items()})
print('rank over Q:', len(piv), '(%.1fs)' % (time.time()-t0))
lam = F(1, 8)
target = dict(I); target[Hk] = target.get(Hk, 0) - lam
v, combo, r = red(target, {})
print('I - H/8 reduces to zero:', not v)
# X = -combo (since target - sum combo_j col_j = 0 => target = D(sum combo_j e_j)) ; verify directly
X = {keys[j]: -x for j, x in combo.items()}
X = {k: -v for k, v in X.items()}   # red subtracts multiples, so target = sum(combo) cols with sign as accumulated
DX = im.differential(p, X)
lhs = {idx[k]: F(v) for k, v in DX.items()}
diff = {k: target.get(k, 0) - lhs.get(k, 0) for k in set(target) | set(lhs)}
diff2 = {k: target.get(k, 0) + lhs.get(k, 0) for k in set(target) | set(lhs)}
print('direct check D X == I - H/8 :', not any(diff.values()), ' or with opposite sign convention:', not any(diff2.values()), ' |X| =', len(X))
print("primitive Y with D Y = I - H/8:", {k: -v for k, v in X.items()}, " I =", im.include("g", {1: 1}, {2: 1}, 57))
