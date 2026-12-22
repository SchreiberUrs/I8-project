"""kappa_W at nonzero holomorphic momentum: pairing of I mu(h) with I gamma(-h), several splits."""
from fractions import Fraction as F
from fr_common import im
from kappa_w import shuffle_sign, pair_terms
vals = set()
for (h, mu, ga) in [({0: 1}, {4: 1}, {4: 1}), ({0: 1, 2: -1}, {3: 1}, {3: 1}), ({1: 2}, {4: 1}, {4: 1})]:
    hm = {a: -v for a, v in h.items()}
    for J1 in (3, 12, 33, 48, 7, 56, 1, 62):
        fk, kf = pair_terms(im.include('m', h, mu, J1), im.include('g', hm, ga, 63 ^ J1))
        n1 = bin(J1).count('1')
        val = (fk - kf) * (-1) ** n1 * shuffle_sign(J1, 63 ^ J1)
        vals.add(val); print('h', h, 'J_mu', J1, '->', val)
print('distinct values at nonzero h:', vals)
