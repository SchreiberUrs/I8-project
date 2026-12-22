"""Exact A6 character on the six-leg joint Ward kernel."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import lcm, prod


def power(g, k):
    result = tuple(range(len(g)))
    for _ in range(k):
        result = tuple(g[i] for i in result)
    return result


def cycles(g):
    unseen = set(range(len(g)))
    lengths = []
    while unseen:
        i = min(unseen)
        length = 0
        while i in unseen:
            unseen.remove(i)
            i = g[i]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def fixed(g):
    return sum(i == j for i, j in enumerate(g))


def diagonal(g):
    # D = exterior square of the five-dimensional standard representation.
    return ((fixed(g) - 1)**2 - (fixed(power(g, 2)) - 1)) // 2


def residual(g):
    # At a fixed leg B has character fixed(g)-2, including for g^2.
    f = fixed(g)
    local = ((f - 2)**2 - (fixed(power(g, 2)) - 2)) // 2
    return f * local - 2 * diagonal(g)


def determinant_plus(g, character, dim):
    # Newton identities for exterior-power traces, including exterior zero.
    wedge = [1]
    traces = [0] + [character(power(g, k)) for k in range(1, dim + 1)]
    for k in range(1, dim + 1):
        numerator = sum((-1)**(j-1)*traces[j]*wedge[k-j] for j in range(1, k+1))
        assert numerator % k == 0
        wedge.append(numerator // k)
    return sum(wedge)


def certificate():
    table = Counter()
    for g in permutations(range(6)):
        lengths = cycles(g)
        if (6 - len(lengths)) % 2:
            continue
        order = lcm(*lengths)
        # Fourier projection to the (-1)-eigenspace of D-perp/D.
        minus = (Fraction(sum((-1)**k * residual(power(g, k))
                              for k in range(order)), order) if order % 2 == 0 else 0)
        if minus:
            assert minus > 0 and minus.denominator == 1
            trace = 0
        else:
            assert order % 2 == 1
            raw = prod(2 * (fixed(power(g, k)) - 2) for k in lengths)
            det = determinant_plus(g, diagonal, 10)
            assert det and raw % det == 0
            trace = raw // det
        table[lengths, int(minus), trace] += 1
    assert sum(table.values()) == 360
    assert sum(trace * size for (_, _, trace), size in table.items()) == 0
    return table


if __name__ == "__main__":
    for (cycle, minus, trace), size in sorted(certificate().items()):
        print(cycle, "count", size, "minus", minus, "joint trace", trace)
