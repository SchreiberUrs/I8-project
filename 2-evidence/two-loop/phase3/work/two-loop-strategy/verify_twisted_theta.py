"""Exact checks for the two-loop Schwinger calculation on R x C^5.

Use python -B verify_twisted_theta.py.  Only Python's standard library is needed.
Geometric weights use the unit Fourier normalization of the accompanying proof.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial, prod
from random import Random


def exterior(left, right):
    return left[0] * right[1] - left[1] * right[0]


def rising(x, count):
    return prod(x + i for i in range(count))


def dirichlet_moment(exponents):
    return prod(rising(F(1, 2), k) for k in exponents) / rising(F(3, 2), sum(exponents))


def det(rows):
    matrix = [[F(x) for x in row] for row in rows]
    result = F(1)
    for j in range(len(matrix)):
        pivot = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            return F(0)
        if j != pivot:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            result *= -1
        diagonal = matrix[j][j]
        result *= diagonal
        for i in range(j + 1, len(matrix)):
            multiplier = matrix[i][j] / diagonal
            for k in range(j + 1, len(matrix)):
                matrix[i][k] -= multiplier * matrix[j][k]
    return result


def holomorphic_jacobian(path_momenta, weight):
    rows = []
    for a, momenta in enumerate(path_momenta):
        u = (weight[0] - (a == 0), weight[1] - (a == 1))
        for p in momenta:
            rows.append([entry * c for entry in u for c in p])
    return det(rows)


def path_graph(lengths):
    paths = []
    index = 2
    for size in lengths:
        vertices = [0, *range(index, index + size - 1), 1]
        index += size - 1
        paths.append(list(zip(vertices, vertices[1:])))
    return paths


def colorings(lengths):
    paths = path_graph(lengths)
    edges = [e for path in paths for e in path]
    interior = [[v for _, v in path[:-1]] for path in paths]
    total = centered = 0
    for mask in range(1 << len(edges)):
        degree = [0] * 12
        for i, edge in enumerate(edges):
            degree[edge[(mask >> i) & 1]] += 1
        if degree[0] not in (0, 2) or degree[1] not in (0, 2):
            continue
        odd = [i for i in range(2, 12) if degree[i] == 1]
        if len(odd) != 1:
            continue
        total += 1
        mu_path = next(i for i, vertices in enumerate(interior) if odd[0] in vertices)
        for j, vertices in enumerate(interior):
            if j == mu_path:
                continue
            if all(len(legs) - (k in (mu_path, j)) <= 4 for k, legs in enumerate(interior)):
                centered += len(vertices)
    return total, centered


def check_euler_form(lengths, rng):
    """Compute the curvature of the two-plane of cycle vectors in edge space."""
    paths = [[rng.randrange(1, 5) for _ in range(length)] for length in lengths]
    gradients = [[(rng.randrange(-4, 5), rng.randrange(-4, 5)) for _ in path] for path in paths]
    path_sum = [sum(x * x for x in path) for path in paths]
    tangents = [[sum(g[j] for g in ds) for j in range(2)] for ds in gradients]
    a, b, c = path_sum
    gram_det = a * b + a * c + b * c
    inverse = [[F(b + c, gram_det), F(-c, gram_det)],
               [F(-c, gram_det), F(a + c, gram_det)]]
    wc = [[1, 0], [0, 1], [-1, -1]]

    def normal_pair(u, v):
        # Inner product of derivatives transverse to the cycle 2-plane.
        full = F(0)
        au = [F(0), F(0)]
        bv = [F(0), F(0)]
        for k, path in enumerate(paths):
            for r, g in zip(path, gradients[k]):
                du = F(wc[k][0] * g[u], 2 * r)
                dv = F(wc[k][1] * g[v], 2 * r)
                full += du * dv
                for j in range(2):
                    au[j] += du * r * wc[k][j]
                    bv[j] += dv * r * wc[k][j]
        return full - sum(au[i] * inverse[i][j] * bv[j] for i in range(2) for j in range(2))

    actual = 4 * gram_det * (normal_pair(0, 1) - normal_pair(1, 0))
    expected = sum(path_sum[k] * exterior(tangents[(k + 1) % 3], tangents[(k + 2) % 3])
                   for k in range(3))
    assert actual == expected


def main():
    rng = Random(151013)
    shapes = [x for x in combinations_with_replacement(range(1, 7), 3) if sum(x) == 13]
    assert len(shapes) == 5
    for lengths in shapes:
        sizes = [k - 1 for k in lengths]
        exponents = [5 - m for m in sizes]
        base = F(1, 4) * dirichlet_moment(exponents) / prod(factorial(m) for m in sizes)
        data = [[tuple(rng.randrange(-7, 8) for _ in range(5)) for _ in range(m)] for m in sizes]
        # Conserve all ten external momenta, with zero input at both hubs.
        data[-1][-1] = tuple(-sum(p[i] for path in data for p in path) + data[-1][-1][i]
                              for i in range(5))
        central = holomorphic_jacobian(data, [F(1, 3)] * 3) * 3**5
        assert central
        for w in ((F(1, 7), F(2, 7), F(4, 7)), (F(5, 11), F(4, 11), F(2, 11))):
            assert holomorphic_jacobian(data, w) == central * prod(t**k for t, k in zip(w, exponents))
        for _ in range(3):
            check_euler_form(lengths, rng)
        print(lengths, "base", base, "oriented colorings, centered charge placements", colorings(lengths))
    assert F(1, 4) * dirichlet_moment([1, 0, 0]) == F(1, 12)
    print("Bitriangle undifferentiated weight 1/12 after stripping the Fourier factors.")


if __name__ == "__main__":
    main()

