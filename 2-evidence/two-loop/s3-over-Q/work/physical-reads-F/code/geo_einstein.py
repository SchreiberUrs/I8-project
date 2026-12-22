"""geo: twisted representatives of the Einstein test and the BF kernel (own read-out)."""
from fractions import Fraction as F
from fr_common import im
from dmatrix import dcols, solve
# leg 1: mu = f2 (holomorphic vector index 1), h = e1, mask 2 (b2), amplitude -1/2
L1 = im.include('m', {0: 1}, {1: F(-1, 2)}, 2)
L3 = im.include('m', {0: -1, 1: -1}, {2: F(-1, 2)}, 4)
print('leg1 lift:', dict(L1)); print('leg3 lift:', dict(L3))
L2 = im.include('g', {1: 1}, {2: F(8)}, 57)
print('leg2 (gamma 8 e3, mask 57) lift has', len(L2), 'components; blocks:', sorted({k[0] for k in L2}))
B, idx, cols = dcols({1: 1})
# closedness of L2 under D(e2)
DL2 = im.differential({1: 1}, L2)
print('D(e2) L2 == 0 :', not any(DL2.values()))
Hwave = {('H', (2, 2)): F(1)}          # raised e3 e3 (independent entry)
DH = im.differential({1: 1}, Hwave)
print('D(e2) Hwave == 0 :', not any(DH.values()))
target = {idx[k]: F(v) for k, v in L2.items()}
for k, v in Hwave.items(): target[idx[k]] = target.get(idx[k], 0) - v
target = {r: x for r, x in target.items() if x}
z, rank = solve(cols, target, len(B))
print('rank D(e2) =', rank, '; L2 - Hwave in image of D(e2):', z is not None)
# control: Hwave alone is NOT a boundary, and 2*Hwave differs from L2 by a non-boundary
z2, _ = solve(cols, {idx[('H', (2, 2))]: F(1)}, len(B)); print('Hwave itself a boundary? ', z2 is not None)
t3 = dict(target); t3[idx[('H', (2, 2))]] = t3.get(idx[('H', (2, 2))], 0) - 1
z3, _ = solve(cols, {r: x for r, x in t3.items() if x}, len(B)); print('L2 - 2 Hwave a boundary? ', z3 is not None)
