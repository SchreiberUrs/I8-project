"""Small finite checks for the flag and circle arguments in TWO-LOOP-STRATEGY.

No external libraries or project files are needed. The symbol calculation in
the memo, not the finite range exercised here, proves the all-arity formula.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial


def weak_compositions(total, slots):
    if slots == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, slots - 1):
            yield (first,) + tail


def weights_of_symmetric_exterior(n, q, dim):
    """Weight multiplicities of Sym^n(exterior^q C^dim)."""
    subsets = list(combinations(range(dim), q))
    weights = Counter()
    for powers in weak_compositions(n, len(subsets)):
        weight = [0] * dim
        for power, chosen in zip(powers, subsets, strict=True):
            for i in chosen:
                weight[i] += power
        weights[tuple(weight)] += 1
    return weights


def highest_weights(weights, dim):
    rho = tuple(reversed(range(dim)))
    alternants = []
    for perm in permutations(range(dim)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(dim), 2))
        alternants.append((tuple(rho[i] - rho[k] for i, k in enumerate(perm)), (-1)**inversions))
    result = {}
    for weight in weights:
        if any(a < b for a, b in zip(weight, weight[1:])):
            continue
        multiplicity = sum(sign * weights[tuple(x + y for x, y in zip(weight, shift))]
                           for shift, sign in alternants)
        assert multiplicity >= 0
        if multiplicity:
            result[weight] = multiplicity
    return result


def transpose(parts):
    return tuple(sum(k > i for k in parts) for i in range(max(parts, default=0)))


def verify_flags():
    checked = 0
    for n in range(5, 13):
        for q in (1, 2, 3):
            full = highest_weights(weights_of_symmetric_exterior(n, q, 4), 4)
            allowed = []
            for highest, multiplicity in full.items():
                parts = transpose(highest)
                tau = parts + (0,) * (n - len(parts))
                if tau[:2] == (4, 4) and tau[-2:] == (0, 0):
                    assert sum(tau) == n * q and multiplicity == 1
                    allowed.append(tau)
            if q == 2:
                expected = {(4,) * (j + 2) + (2,) * (n - 4 - 2*j) + (0,) * (j + 2)
                            for j in range((n - 4)//2 + 1)}
                assert set(allowed) == expected
                checked += len(expected)
                for tau in allowed:
                    if tau.count(4) == 2:
                        continue  # the half-BPS seed has an explicit soft test
                    children = set()
                    for i in range(n-1):
                        if tau[i] >= 2 and tau[i] > tau[i+1]:
                            shorter = list(tau)
                            shorter[i] -= 2
                            shorter.pop()
                            children.add(tuple(shorter))
                    assert children and all(c[:2] == (4, 4) and c[-2:] == (0, 0) for c in children)
            else:
                assert not allowed
    return checked


def circle_checks():
    # Replace zeta(2), zeta(4) and the powers of pi by their rational factors.
    simple_square = Fraction(4, factorial(7))
    simple_cross = Fraction(1, factorial(7))
    sym_box = 2*simple_square - simple_cross
    assert sym_box == Fraction(1, 720)
    compact = Fraction(2**8, 2) * Fraction(1, 6) / (4**5 * 2) * sym_box
    genus_two = Fraction(4, 3) * Fraction(1, 90) / 4**5
    assert compact == genus_two == Fraction(1, 69120)
    assert Fraction(4, 6 * 4**3) == Fraction(1, 96)
    pure_cube = Fraction(36, factorial(9))
    mixed_cube = Fraction(4, factorial(9))
    cubic_stu = 3 * (2*pure_cube - 3*mixed_cube)
    assert cubic_stu == Fraction(1, 2016)
    common = Fraction(2**8, 2 * 2 * 4**5)
    weight_six = common * Fraction(3, factorial(3))
    assert weight_six == Fraction(1, 32)
    weight_twelve = common * Fraction(2, 90*factorial(3)) * cubic_stu
    assert weight_twelve == Fraction(4, 9*945*4**6) == Fraction(1, 8709120)
    genus_two_stu = Fraction(24, 5*6**2*4**6)
    assert genus_two_stu == Fraction(3, 10*96**2) == Fraction(1, 30720)
    return tuple(map(str, (weight_six, compact, weight_twelve, genus_two_stu)))


def modular_pairing():
    pairs = []
    for w in range(0, 19, 2):
        weight_s = Fraction(w - 7, 2)
        weight_t = Fraction(11 - w, 2)
        roots = [{u, 1-u} for u in (weight_s, weight_t)]
        exponents = {a+b-1 for a in roots[0] for b in roots[1]}
        casimir_delta = weight_s*(1-weight_s) - weight_t*(1-weight_t)
        assert weight_s + weight_t == 2 and casimir_delta == 9-w
        assert exponents == {-1, 1, weight_s-weight_t, weight_t-weight_s} and 0 not in exponents
        pairs.append((w, 18-w, int(casimir_delta)))
    return pairs


def tilt_test():
    # Six real massless, conserved momenta spanning Minkowski four-space.
    p = [(1,1,0,0),(1,-1,0,0),(1,0,1,0),(1,0,-1,0),(-2,0,0,2),(-2,0,0,-2)]
    assert all(sum(c) == 0 for c in zip(*p))
    def dot(x, y):
        return x[0]*y[0] - sum(a*b for a, b in zip(x[1:], y[1:]))
    assert all(dot(x, x) == 0 for x in p)
    gram = [[2*dot(x, y) for y in p] for x in p]
    assert all(sum(row) == 0 for row in gram)
    first = [x[0] for x in p]
    tilt = [x[3] for x in p]
    def quadratic(x):
        return sum(x[i]*x[j]*gram[i][j] for i in range(6) for j in range(6))
    before = quadratic(first)
    after = quadratic([x + y for x, y in zip(first, tilt)])
    assert before != after
    return before, after


if __name__ == "__main__":
    print("Checked Bose flag summands", verify_flags())
    print("Circle and genus coefficients after stripping the periods", circle_checks())
    print("Torus complement weights and Casimir differences", modular_pairing())
    print("Tilted and untilted quadratic test", tilt_test())
