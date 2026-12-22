"""Count the nonzero longitudinal theta Jacobians on the released ten-wave fixture."""
from collections import Counter
from itertools import combinations
from math import factorial, prod
from verify_twisted_theta import path_graph

FIXTURE = ((1,0,0,0,0), (1,0,0,0,0), (0,1,0,0,0), (0,1,0,0,0),
           (0,0,1,0,0), (0,0,0,1,0), (1,1,1,1,0), (1,-1,0,1,0),
           (0,0,0,0,1), (-4,-2,-2,-3,-1))


def integer_det(columns):
    a = [list(row) for row in zip(*columns)]
    last, sign = 1, 1
    for j in range(len(a) - 1):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[j][j]
        for k in range(j+1, len(a)):
            factor = a[k][j]
            for l in range(j+1, len(a)):
                a[k][l] = (a[k][l]*pivot-factor*a[j][l]) // last
        last = pivot
    return sign*a[-1][-1]


def oriented_counts(lengths):
    paths = path_graph(lengths)
    edges = [e for path in paths for e in path]
    where = {v: a for a, path in enumerate(paths) for _, v in path[:-1]}
    count = Counter()
    for mask in range(1 << len(edges)):
        degree = [0]*12
        for i, edge in enumerate(edges):
            degree[edge[(mask >> i) & 1]] += 1
        if degree[0] not in (0,2) or degree[1] not in (0,2):
            continue
        mid = [v for v in range(2,12) if degree[v] == 1]
        if len(mid) == 1:
            count[where[mid[0]]] += 1
    assert sum(count.values()) == 40
    return count


def count_fixture(lengths):
    sizes = [k-1 for k in lengths]
    oriented = oriented_counts(lengths)
    labels = set(range(10))
    partitions, surviving = 0, 0
    spectrum = Counter()
    for left in combinations(range(10), sizes[0]):
        rest = labels.difference(left)
        for right in combinations(sorted(rest), sizes[1]):
            third = tuple(sorted(rest.difference(right)))
            groups = (left,right,third)
            # Use (1,0), (0,1), (1,1) as the three projective loop directions.
            cols = [(FIXTURE[j] if a != 1 else (0,)*5) + (FIXTURE[j] if a != 0 else (0,)*5)
                    for a, group in enumerate(groups) for j in group]
            det = integer_det(cols)
            if not det:
                continue
            partitions += 1
            spectrum[abs(det)] += 1
            mu = next(a for a, group in enumerate(groups) if 8 in group)
            assert 9 not in groups[mu]  # the two longitudinally charged labels must separate
            surviving += oriented[mu]*prod(factorial(m-int(a == mu)) for a,m in enumerate(sizes))
    return partitions, surviving, spectrum


if __name__ == "__main__":
    assert all(sum(x[i] for x in FIXTURE) == 0 for i in range(5))
    total=0
    for lengths in ((1,6,6),(2,5,6),(3,4,6),(3,5,5),(4,4,5)):
        n, terms, spectrum = count_fixture(lengths)
        total += terms
        print(lengths, "nonzero named partitions", n, "labelled oriented terms", terms,
              "absolute determinants", dict(sorted(spectrum.items())))
    print("All five shapes, before automorphism factors and tensor zeros:", total)
