"""Recompute the strict-plane order-three control from the lower graphs and upper words."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import json
import zipfile

ROOT = Path(__file__).resolve().parent
CERT = ROOT.parent / "certificates"


def lower_graph_value(graph, diagonal):
    """Contract d_t Pi^{a,3}=C_at and its negative transpose, ending on vertical jets."""
    size = len(graph) // 2
    targets = [[e for e, target in enumerate(graph) if target == i] for i in range(size + 1)]
    if any(len(edges) != 1 for edges in targets[:-1]):
        return 0
    total = 0
    for axes in product(range(3), repeat=size):
        for reversals in product(range(2), repeat=size):
            labels = []
            for axis, reverse in zip(axes, reversals):
                labels.extend((3, axis) if reverse else (axis, 3))
            if any(labels[e] != 3 for e in targets[-1]):
                continue
            if all(labels[edges[0]] == axis for edges, axis in zip(targets, axes)):
                total += (-1)**sum(reversals) * prod(diagonal[axis] for axis in axes)
    return total


def upper_word_value(word, diagonal):
    """Transverse Kronecker deltas and oriented two-plane minors on the six soft legs."""
    if len(word) != 14:
        return 0
    soft = (0, 4, 5, 6, 7, 8)
    hard = {1: (1, 0), 2: (0, 1), 3: (-1, -1)}
    targets = list(word[:2])
    weight = -2 * 6 * factorial(3) * factorial(5)
    for start in range(2, 14, 3):
        triple = word[start:start + 3]
        transverse = [j for j in range(3) if triple[j] in soft]
        if len(transverse) != 1:
            return 0
        j = transverse[0]
        targets.append(triple[j])
        a, b = (hard[k] for k in triple if k in hard)
        weight *= (-1)**j * (a[0]*b[1] - a[1]*b[0])
    if not weight or sorted(targets) != list(soft):
        return 0
    # Sum actual component assignments. Each delta equates its soft source and target.
    pairs = [(i, soft.index(target)) for i, target in enumerate(targets)]
    trace = sum(prod(diagonal[a] for a in assignment)
                for assignment in product(range(3), repeat=6)
                if all(assignment[i] == assignment[j] for i, j in pairs))
    return weight * trace


def jacobi_pair(i, j):
    """Polynomial for sum_cyclic x^(2i+1) (y-z)^(2j+1)."""
    result = Counter()
    for shift in range(3):
        for k in range(2*j + 2):
            powers = (2*i + 1, 2*j + 1 - k, k)
            rotated = powers[shift:] + powers[:shift]
            result[rotated] += (-1)**k * comb(2*j + 1, k)
    return result


def parts(p):
    bins = {}
    for name, pairs in (("classical", [(0, 3), (3, 0)]), ("mixed", [(1, 2), (2, 1)])):
        part = Counter()
        for i, j in pairs:
            for key, value in jacobi_pair(i, j).items():
                part[key] += p[i]*p[j]*value
        bins[name] = {key: value for key, value in part.items() if value}
    return bins


def evaluate(poly, point):
    return sum(c * prod(a**n for a, n in zip(point, powers)) for powers, c in poly.items())


def control():
    with zipfile.ZipFile(CERT / "20261116T141606Z-seven-current.zip") as z:
        def read(name):
            return z.read(name).decode("utf-8-sig")
        pair_graph = tuple(map(int, read("night-rank4/gram-graphs-2.txt").splitlines()[0].split()))
        four = [tuple(map(int, line.split())) for line in read("night-rank4/gram-graphs-4.txt").splitlines()]
        cols = json.loads(read("night-rank4/gram-independent-bases.json"))["W2"]["cols"]
        coefs = list(map(Q, json.loads(read("work/second-night/calibration.json"))["centered"]))
    assert len(cols) == len(coefs) == 14
    upper = json.loads((CERT/"nine-leg-reference"/"current.json").read_text(encoding="utf-8-sig"))
    nums = list(map(int, upper["nums"]))
    assert len(nums) == len(upper["words"]) == 1394
    point = (2, 3, 5)
    rows = []
    for diagonal in [(1, -1, 0), (1, 1, -2), (1, 2, -3)]:
        p1 = -Q(lower_graph_value(pair_graph, diagonal), 2)
        p2 = sum(c*lower_graph_value(four[i], diagonal) for i, c in zip(cols, coefs))
        raw = sum(n*upper_word_value(w, diagonal) for n, w in zip(nums, upper["words"]) if n)
        p3 = Q(raw, int(upper["den"])*factorial(6))
        p = [Q(1), p1, p2, p3]
        assert p1 == -Q(sum(x*x for x in diagonal), 2)
        assert p == [(6*p1)**i/factorial(2*i+1) for i in range(4)]
        pol = parts(p)
        c, m = pol["classical"], pol["mixed"]
        assert c and set(c) == set(m) and all(c[key] == -m[key] for key in c)
        sample = [evaluate(s, point) for s in (c, m)]
        assert all(sample) and sum(sample) == 0
        # Change just the upper coefficient by +1 and recompute the two attachments.
        altered = parts([*p[:3], p3+1])
        wrong = sum(evaluate(s, point) for s in altered.values())
        assert wrong
        rows.append(dict(diagonal=diagonal, divided_coefficients=list(map(str, p[1:])),
                         monomials=len(c), determinant_triple=point,
                         classical_mixed=list(map(str, sample)), residual="0",
                         wrong_p3_plus_one=str(wrong)))
    return rows


if __name__ == "__main__":
    print(json.dumps(control(), indent=2))
