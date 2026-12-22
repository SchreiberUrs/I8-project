from fractions import Fraction as F
from fr_common import im
from collections import Counter
c = Counter()
for J1 in range(64):
    Lm = im.include('m', {}, {4: 1}, J1); Lg = im.include('g', {}, {4: 1}, 63 ^ J1)
    for (t, k), v in Lm.items():
        if t.startswith('K'):
            if Lg.get((t[1:], k)): c[('mu-src', t, '<->', 'ga-fld')] += 1
        elif Lg.get(('K' + t, k)): c[('mu-fld', t, '<->', 'ga-src')] += 1
print(dict(c))
