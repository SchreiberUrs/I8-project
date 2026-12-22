from fractions import Fraction as F
from itertools import product
from fr_common import im, perm_sign
from kappa_w import shuffle_sign, pair_terms
import sys
i = 4
data = []
for J1 in range(64):
    J2 = 63 ^ J1
    fk, kf = pair_terms(im.include('m', {}, {i: 1}, J1), im.include('g', {}, {i: 1}, J2))
    data.append((J1, fk, kf))
# search sign conventions: value = (FK + s_KF * KF) * (-1)^(a*n1 + b*n1(n1-1)/2 + c*n2(n2-1)/2 + d*n1*n2) / shuffle
best = []
for sKF, a, b, c, d in product((1, -1), (0, 1), (0, 1), (0, 1), (0, 1)):
    vals = set()
    for J1, fk, kf in data:
        n1 = bin(J1).count('1'); n2 = 6 - n1
        sg = (-1) ** (a * n1 + b * (n1 * (n1 - 1) // 2) + c * (n2 * (n2 - 1) // 2) + d * n1 * n2)
        vals.add((fk + sKF * kf) * sg * shuffle_sign(J1, 63 ^ J1))
    if len(vals) == 1: best.append(((sKF, a, b, c, d), vals.pop()))
print('sign conventions giving a split-independent pairing:', best)
