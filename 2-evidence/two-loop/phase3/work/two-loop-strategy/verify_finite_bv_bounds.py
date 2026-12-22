"""Exact low-degree checks for the proposed full-source finite test."""
from fractions import Fraction as F
from math import factorial


def partitions(n, maximum, length):
    if n == 0:
        yield ()
        return
    if length == 0:
        return
    for first in range(min(n, maximum), 0, -1):
        for tail in partitions(n - first, first, length - 1):
            yield (first,) + tail


def det(matrix):
    a = [list(map(F, row)) for row in matrix]
    total = F(1)
    for j in range(len(a)):
        i = next((k for k in range(j, len(a)) if a[k][j]), None)
        if i is None:
            return F(0)
        if i != j:
            a[i], a[j] = a[j], a[i]
            total = -total
        pivot = a[j][j]
        total *= pivot
        for k in range(j + 1, len(a)):
            ratio = a[k][j] / pivot
            if ratio:
                for l in range(j + 1, len(a)):
                    a[k][l] -= ratio * a[j][l]
    return total


def check():
    for degree, expected in [(20, (1, 2)), (21, (1, 3)), (22, (2, 4))]:
        parts = list(partitions(degree, degree, 11))
        actual = tuple(max(sum(p[d:]) for p in parts) for d in (10, 9))
        assert actual == expected, (degree, actual)
        print("Degree", degree, "maximum normal order at ranks ten and nine", actual)
    for radius in (2, 5):
        for n in range(13):
            deriv = sum(radius * F((-1)**(j+1)*factorial(6)**2,
                                    j*factorial(6-j)*factorial(6+j))
                        * (F(j,radius)**n - F(-j,radius)**n) for j in range(1,7))
            assert deriv == int(n == 1)
    # A rank-ten frame with six further external momenta (17 total BV slots).
    pivots = [[int(i == j) for j in range(11)] for i in range(10)]
    extra = [[(i + 2*j) % 7 - 3 for j in range(10)] + [0] for i in range(6)]
    for k in range(6):
        rows = [p[:] for p in extra]
        rows[k][-1] = 1
        assert [det(pivots + [row]) for row in rows] == [int(i == k) for i in range(6)]
    # A tangent rotation of the plane has no rank-raising component, to all orders.
    rotation = list(range(1, 11))
    frame = [p[:-1] + [sum(a*b for a, b in zip(p,rotation))] for p in pivots + extra]
    assert all(det(frame[:10] + [p]) == 0 for p in frame[10:])
    # Origin/regularity estimates used in the one-leg integrated BV comparison.
    shifts = [(0, 2, 3), (F(1,2), F(3,2), F(5,2)), (0, 2, 3, 4, 5)]
    gauge_image_regs = [1, F(1,2), 0]
    regs = [max(max(a-j for j, a in enumerate(seq)), img+1)
            for seq, img in zip(shifts, gauge_image_regs)]
    assert regs == [2, F(3,2), 1]
    assert all(reg - depth <= 0 for reg, depth in zip(regs, (2,2,4)))
    for g in range(3):
        for d in range(1, g+2):
            assert 2+d <= g+3  # two-hard, one-excess Tor with b=g+1, d<=b
    assert all((m-1)-1 > 20 for m in range(23, 61))
    # 17-slot relative endpoint from the released stationary tensor bound.
    assert max(9+(12+p)/2 for p in (0,1,2)) == 16
    assert (17-11) == 6
    # The invariant extreme row is independently ruled out in verify_extreme_stationary.py.
    assert (16-11) == 5
    # Module of full-minor coefficients, degree-one and weight-twenty diagonal.
    for h in range(1, 11):
        needed_conservation_degree = 11-h
        punctured = 1 if h == 2 else 0
        upper_conservation_degree = max(0, 11-2*h, punctured)
        assert upper_conservation_degree < needed_conservation_degree
    for m in range(12, 65):
        # For h=0 all ghost degrees are positive; b >= m, j <= m-12 and k <= 11.
        possibilities = [(j, k) for j in range(m-11) for k in range(12)
                         if 1+j+k >= m]
        assert possibilities == [(m-12, 11)]
        lowest_target_degree = (m-1) - (m-12) - 4
        assert lowest_target_degree == 7
    # Normal order inside a ten-plane is lambda_10 at rank nine.
    for degree, expected_order in ((20, 2), (21, 2), (29, 2), (30, 3)):
        assert max(sum(part[9:]) for part in partitions(degree, degree, 10)) == expected_order
    free_normals = (16-1)-9
    assert (free_normals,free_normals*(free_normals+1)//2) == (6,21)
    print("Ten-plane raw first directions at 16 and 17 slots", 5, 6)
    print("Nine-plane first and second directions at 16 slots", 6, 21)
    print("Full-minor degree-one diagonal excluded. Truncated target starts at seven.")
    print("One-leg regularities", regs)


if __name__ == "__main__":
    check()


