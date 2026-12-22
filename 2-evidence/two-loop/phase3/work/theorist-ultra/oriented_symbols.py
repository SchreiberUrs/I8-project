"""Oriented normal symbols, cyclic principal values, and a two-flux open CJS ghost line."""
import hashlib
import itertools
import json
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = {
    "loop/two-loop-B/outbox/NOTE-B-0010-12.md": "0fdecb567df05906d14c11f439df825c4fbc4ec9b44d5e831ff05bdc8098d17a",
    "work/two-loop-strategy/TWO-LOOP-PROOFS.md": "2c391439af2d3dbf538657d4b4d916542035e412bd54de8e266a4d4df3ca7e7b",
    "work/two-loop-strategy/verify_anchor_residues.py": "e0599b23cb15ca24dc8150c956ba8b580a82987a60cdf90daf71c07ab25bd571",
}
signature = (-1,)+(1,)*10
N = 10


def add(target, source, coefficient=1):
    for mask, entry in source.items():
        target[mask] = target.get(mask, 0) + coefficient*entry
        if not target[mask]:
            del target[mask]
    return target


@lru_cache(maxsize=None)
def blade_sign(left, right):
    swaps = sum((right & ((1 << i)-1)).bit_count() for i in range(11) if left & (1 << i))
    return (-1)**(swaps+bool(left & right & 1))


def word(*factors):
    result = {0: 1}
    for factor in factors:
        nxt = {}
        for a, ca in result.items():
            for b, cb in factor.items():
                add(nxt, {a ^ b: ca*cb*blade_sign(a, b)})
        result = nxt
    return result


def gamma(i):
    return {1 << i: 1}


def slash(v):
    return {1 << i: t for i, t in enumerate(v) if t}


def dot(v, w):
    return sum(g*s*t for g, s, t in zip(signature, v, w))


def between(nodes, marks):
    return word(nodes[0], marks[0], nodes[1], marks[1], nodes[2])


def simplex(exps):
    return Q(prod(factorial(e) for e in exps), factorial(sum(exps)+2))


def shifted(momenta, marks):
    """Feynman simplex, after integrating ten tangent momenta at unit mass."""
    p, t = momenta
    total = tuple(a+b for a, b in zip(p, t))
    shifts = [(0,)*10, p, total]
    mass = dot(total, total)
    result = {}
    all_normal = between([gamma(N)]*3, marks)
    add(result, all_normal, mass**4*simplex([4, 0, 4])/24)
    for normal in range(3):
        a, b = (i for i in range(3) if i != normal)
        nodes = [gamma(N)]*3
        for axis in range(10):
            nodes[a] = nodes[b] = gamma(axis)
            add(result, between(nodes, marks), signature[axis]*mass**4*simplex([4, 0, 4])/48)
        for i, j in itertools.product(range(3), repeat=2):
            # The mean shift at site a is sum_i u_i (Q_a-Q_i).
            nodes[a] = slash(tuple(x-y for x, y in zip(shifts[a], shifts[i])))
            nodes[b] = slash(tuple(x-y for x, y in zip(shifts[b], shifts[j])))
            exp = [3, 0, 3]
            exp[i] += 1
            exp[j] += 1
            add(result, between(nodes, marks), -mass**3*simplex(exp)/6)
    return result


def sphere_method(momenta, marks):
    """Unshifted expansion of the twelve-dimensional angular mean of odd numerator / q."""
    p, t = momenta
    total = tuple(a+b for a, b in zip(p, t))
    shifts = [(0,)*10, p, total]
    # 0..11 are contravariant coordinates, 12 and 13 contractions with p and total.
    def metric(i, j):
        if i > j:
            return metric(j, i)
        if j < 12:
            return signature[i] if i == j and i < 10 else int(i == j)
        if i < 12:
            return shifts[j-11][i] if i < 10 else 0
        return dot(shifts[i-11], shifts[j-11])

    @lru_cache(maxsize=None)
    def wick(indices):
        if not indices:
            return 1
        if len(indices) % 2:
            return 0
        return sum(metric(indices[0], indices[j])*wick(indices[1:j]+indices[j+1:])
                   for j in range(1, len(indices)) if metric(indices[0], indices[j]))

    @lru_cache(maxsize=None)
    def integrated(indices, degree):
        value = Q(0)
        for l1 in range(degree+1):
            for q2 in range((degree-l1)//2+1):
                l2 = degree-l1-2*q2
                coeff = (-1)**(l1+l2+q2)*comb(l2+q2, q2)*2**(l1+l2)*dot(total, total)**q2
                factors = tuple(sorted(indices+(12,)*l1+(13,)*l2))
                value += Q(coeff*wick(factors), factorial(5)*prod(range(12, 12+len(factors), 2)))
        return value

    assert dot(p, p) == dot(t, t) == 0
    result = {}
    add(result, between([gamma(N)]*3, marks), 2*integrated((10, 10), 8))
    for normal in range(3):
        sites = [i for i in range(3) if i != normal]
        for choices in itertools.product(range(11), repeat=2):
            # Choice 10 inserts the external shift at this site.
            nodes = [gamma(N)]*3
            indices = []
            degree = 8
            for site, axis in zip(sites, choices):
                if axis == 10:
                    nodes[site] = slash(shifts[site])
                    degree -= 1
                else:
                    nodes[site] = gamma(axis)
                    indices.append(axis)
            weight = integrated(tuple(sorted(indices)), degree)
            if weight:
                add(result, between(nodes, marks), weight)
    return result


def controls():
    def h(n):
        return Q(1, n) if n else Q(0)

    def sign(x):
        return (x > 0)-(x < 0)

    for i, j in itertools.product(range(-18, 19), repeat=2):
        k = -i-j
        v = h(i)*h(j)+h(j)*h(k)+h(k)*h(i)
        expected = -sum(h(other)**2 for axis, other in [(i, j), (j, k), (k, i)] if axis == 0)
        assert v == expected
        if i*j*(i-j):
            assert -sign(i)*sign(j)+sign(j-i)*sign(i)+sign(i-j)*sign(j) == -1
    for cutoff in (1, 2, 7, 23):
        lattice = Q(0)
        for i, j in itertools.product(range(-cutoff, cutoff+1), repeat=2):
            k = -i-j
            lattice += h(i)*h(j)+h(j)*h(k)+h(k)*h(i)
        assert lattice == -6*sum(h(i)**2 for i in range(1, cutoff+1))

    p = (1, 1)+(0,)*8
    t = (-1, 1)+(0,)*8
    cases = {}
    for second in [(2, 3, 4), (3, 4, 5), (5, 6, 7)]:
        marks = [word(slash(k), *(gamma(i) for i in a))
                 for k, a in [(p, (2, 3, 4)), (t, second)]]
        joint = {}
        orderings = []
        for momenta, ordered in [([p, t], marks), ([t, p], marks[::-1])]:
            a = shifted(momenta, ordered)
            b = sphere_method(momenta, ordered)
            assert a == b, (a, b)
            add(joint, a)
            orderings.append({str(k): str(v) for k, v in sorted(a.items())})
        cases[str(second)] = {"orders_before_Pauli_factors": orderings,
                              "sum_before_Pauli_factors": {str(k): str(v) for k, v in sorted(joint.items())}}
    return cases


if __name__ == "__main__":
    for name, wanted in INPUTS.items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == wanted
    print(json.dumps({"sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      "inputs": INPUTS, "flux_cases": controls()}, sort_keys=True, indent=2))

