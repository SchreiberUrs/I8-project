"""Classical flat eleven-dimensional fluxes in an exact split Clifford frame.

Spinors commute in CE degree one. Vector-coframe generators anticommute.
These are source-independent flat leading terms of the superspace maps.
We use B^a=s^t C Gamma^a s, tau E^a=B^a; all lower tensor indices
on the form coefficients use eta. Flux unit mu4 is defined in this file.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import prod
import argparse
import json


DIM = 11
ETA = (1,-1,1,-1,1,-1,1,-1,1,-1,1)


def gamma(axis, basis):
    if axis == 10:
        return basis, (-1)**basis.bit_count()
    j = axis // 2
    sign = (-1)**(basis % (1 << j)).bit_count()
    if axis % 2 and basis & (1 << j):
        sign = -sign
    return basis ^ (1 << j), sign


def apply(axes, basis):
    sign = 1
    for axis in reversed(axes):
        basis, value = gamma(axis, basis)
        sign *= value
    return basis, sign


@cache
def bilinear(axes, lower):
    """Sparse quadrics keyed by two sorted spinor indices."""
    lowering = prod(ETA[a] for a in axes) if lower else 1
    charge = (1,3,5,7,9)
    matrix = {}
    for column in range(32):
        row, sign = apply(charge + axes, column)
        matrix[row,column] = sign * lowering
    if any(matrix.get((j,i)) != val for (i,j),val in matrix.items()):
        raise ValueError("the requested Clifford bilinear is not symmetric")
    result = Counter()
    for pair, value in matrix.items():
        result[tuple(sorted(pair))] += value
    return dict(result)


def accumulate(target, A, B, sign=1):
    for key, x in A.items():
        for other, y in B.items():
            target[tuple(sorted(key + other))] += sign * x * y


def derivative_coefficient(T):
    # Contract one vector coframe in the flat CE differential.
    result = Counter()
    for a in range(DIM):
        if a in T:
            continue
        A = tuple(sorted((a,) + T))
        sign = (-1)**A.index(a)
        accumulate(result, bilinear((a,),False), bilinear(A,True),sign)
    return {k:v for k,v in result.items() if v}


def square_coefficient(T):
    result = Counter()
    for J in combinations(T,2):
        K = tuple(a for a in T if a not in J)
        sign = (-1)**sum(a > b for a in J for b in K)
        accumulate(result, bilinear(J,True), bilinear(K,True),sign)
    return {k:v for k,v in result.items() if v}


def full_check():
    U = range(DIM)
    for T in combinations(U,1):
        assert derivative_coefficient(T) == {}
    ratio = None
    quartic_total = 0
    for T in combinations(U,4):
        d = derivative_coefficient(T)
        s = square_coefficient(T)
        assert d.keys() == s.keys()
        if ratio is None:
            k = next(iter(s))
            ratio = Q(d[k],s[k])
        assert all(d[k] * ratio.denominator == s[k] * ratio.numerator for k in s)
        quartic_total += len(s)
    assert ratio
    normalization = 1 / (2 * ratio)
    return dict(d_mu4_zero_components=11, d_mu7_components=330,
                nonzero_fourspinor_coefficients=quartic_total, d_mu7_over_mu4_square=str(ratio),
                mu7_multiplier_for_half_square=str(normalization))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--slot', nargs='+',type=int,help='ordered vector axes in a unit bilinear')
    args=parser.parse_args()
    if args.slot is None:
        print(json.dumps(full_check()))
    else:
        axes=tuple(args.slot)
        if axes != tuple(sorted(set(axes))) or any(i not in range(DIM) for i in axes) or len(axes) not in (1,2,5):
            raise ValueError("supply one, two or five strictly increasing axes from 0..10")
        terms=bilinear(axes, len(axes)!=1)
        print(json.dumps([[i,j,v] for (i,j),v in sorted(terms.items())]))


if __name__ == '__main__':
    main()
