"""Regenerate the unrestricted nine-leg graph interpolation table from its parent waves."""
from functools import cache
from itertools import permutations
from math import factorial
import numpy as np


PERM4 = tuple(permutations(range(4)))
SIGNS = [(-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
         for p in PERM4]
PERM6 = np.array([p + (6,) for p in permutations(range(6))])


@cache
def determinant(a, b, c, d):
    return sum(sign * a[i] * b[j] * c[k] * d[l]
               for sign, (i, j, k, l) in zip(SIGNS, PERM4))


def check_table(graphs, fixtures, expected):
    assert graphs.shape == (787, 12) and len(fixtures) == len(expected) == 787
    for index, ((w, hs, polarizations), target) in enumerate(zip(fixtures, expected)):
        momenta = [tuple(h) for h in hs] + [tuple(w)]
        values = [[[determinant(momenta[i], tuple(a), x, y)
                    for y in momenta] for x in momenta]
                  for i, a in enumerate(polarizations)]
        maximum = max(abs(value) for a in values for row in a for value in row)
        dtype = np.int64 if factorial(6) * maximum ** 6 < 2 ** 63 else object
        table = np.array(values, dtype=dtype)
        products = np.ones((len(graphs), len(PERM6)), dtype=dtype)
        for leg in range(6):
            left = PERM6[:, graphs[:, 2 * leg]].T
            right = PERM6[:, graphs[:, 2 * leg + 1]].T
            products *= table[PERM6[:, leg], left, right]
        assert products.sum(axis=1).tolist() == target, index
    print("All 787 by 787 unrestricted parent graph evaluations agree.", flush=True)

