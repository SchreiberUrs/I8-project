"""Exact small characters for the degree-twenty normal-rotation test.

No diagram evaluation. SO(3) weights are doubled, so a singlet multiplicity
is the weight-zero dimension minus the weight-two dimension.
"""
from collections import Counter
from itertools import permutations
from weight_twelve_flags import lr_coefficient, rectangles, spin_six_invariants, transpose


def sl2_singlet(partition):
    """Jacobi-Trudi specialization on the SL2 module Sym^2(C^2)."""
    rows = len(partition)
    complete = []
    for degree in range(max(partition) + rows):
        h = Counter()
        for a in range(degree + 1):
            for b in range(degree - a + 1):
                h[2 * (a - (degree - a - b))] += 1
        complete.append(h)
    character = Counter()
    for order in permutations(range(rows)):
        sign = (-1) ** sum(order[i] > order[j] for i in range(rows) for j in range(i + 1, rows))
        product = {0: 1}
        for i, j in enumerate(order):
            degree = partition[i] - i + j
            if degree < 0:
                product = {}
                break
            accumulated = Counter()
            for k, value in product.items():
                for weight, mult in complete[degree].items():
                    accumulated[k + weight] += value * mult
            product = accumulated
        for weight, mult in product.items():
            character[weight] += sign * mult
    return character[0] - character[2]


def harmonics(mu):
    """Stable GL8/O8 restriction followed by D4 triality and SO8/SO7 branching."""
    total = sum(mu)
    multiplicities = Counter()
    for x in range(mu[0] + 1):
        for y in range(x + 1):
            lam = tuple(z for z in (x, x, y, y) if z)
            remaining = total - sum(lam)
            if remaining < 0 or remaining % 2:
                continue
            copies = 0
            for small in rectangles(remaining // 2, mu[0] // 2, len(mu)):
                even = tuple(2 * val for val in small if val)
                copies += lr_coefficient(mu, lam, even)
            if copies:
                for degree in range(x - y, x + y + 1):
                    multiplicities[degree] += copies
    return multiplicities


def run():
    singlets = {tuple(d for d in nu if d): sl2_singlet(tuple(d for d in nu if d))
                for nu in rectangles(6, 6, 3)}
    nonzero = {nu: m for nu, m in singlets.items() if m}
    assert nonzero == {(6,): 1, (4, 2): 1, (2, 2, 2): 1}
    diagrams = []
    for nu in nonzero:
        rho = transpose(nu)
        lam = tuple(1 + (rho[i] if i < len(rho) else 0) for i in range(6))
        diagrams.append(transpose(lam))
    expected = {(6, 6): {0: 1, 2: 1, 4: 1, 6: 1},
                (6, 4, 2): {0: 1, 2: 3, 3: 1, 4: 2},
                (6, 2, 2, 2): {0: 2, 1: 1, 2: 3, 3: 1, 4: 1}}
    assert set(diagrams) == set(expected)
    charges = 0
    for mu in sorted(diagrams, reverse=True):
        spec = harmonics(mu)
        assert dict(spec) == expected[mu]
        assert spin_six_invariants(transpose(mu)) == (sum(spec.values()), 0)
        even_charged = sum(n for ell, n in spec.items() if ell > 0 and ell % 2 == 0)
        charges += even_charged
        print(mu, "normal harmonics", sorted(spec.items()), "charged even", even_charged)
    assert 2 * charges == 24
    print("At most", 2 * charges, "normal-dependent, non-D components including conjugates.")


if __name__ == "__main__":
    run()
