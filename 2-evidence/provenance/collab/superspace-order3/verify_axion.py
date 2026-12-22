"""Exact characteristic read and regular approach for the protected axion output.

Use k_i=e_i and a_i=f_perm[i] in an external eight-dimensional Witt
space with <e_i,f_j>=delta_ij. The curvature endomorphism sends v to
k_i<a_i,v>-a_i<k_i,v>. Strip the common wedge of the four two-forms
and the common linearized-curvature factor from each word.
"""
from fractions import Fraction
from itertools import combinations, permutations


def trace_word(perm, word):
    trace = 0
    for start in range(8):
        index, sign = start, 1
        for leg in reversed(word):
            if index == perm[leg]:
                index = leg
            elif index == 4 + leg:
                index, sign = 4 + perm[leg], -sign
            else:
                break
        else:
            if index == start:
                trace += sign
    return trace


def coefficient(perm):
    assert sorted(perm) == list(range(4))
    assert all(i != j for i, j in enumerate(perm))
    words = list(permutations(range(4)))
    quartic = sum(trace_word(perm, w) for w in words)
    paired = sum(trace_word(perm, w[:2]) * trace_word(perm, w[2:])
                 for w in words)
    return quartic, paired, quartic - Fraction(paired, 4)


def check_regular_path():
    # k_i(t)=e_i+t sum_{j>i} w_ij f_j. k_5 is minus their sum.
    # Each subset mass is 2t times the sum of its internal edge weights.
    weights = {(0, 1): 1, (0, 2): 2, (0, 3): 4,
               (1, 2): 8, (1, 3): 16, (2, 3): -31}
    assert sum(weights.values()) == 0  # the fifth momentum is null
    for size in (2, 3):
        for subset in combinations(range(4), size):
            assert sum(weights[pair] for pair in combinations(subset, 2)) != 0
    print("All ten proper channel slopes are nonzero.")


if __name__ == "__main__":
    check_regular_path()
    for perm, expected in [((1, 2, 3, 0), (8, 0, 8)),
                           ((1, 0, 3, 2), (0, 32, -8))]:
        measured = coefficient(perm)
        assert measured == expected
        print(perm, *measured)
