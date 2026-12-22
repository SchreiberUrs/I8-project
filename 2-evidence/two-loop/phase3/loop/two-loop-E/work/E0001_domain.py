"""Rational tangent and radial-degree certificate for the eta-only homotopy."""
import json
import sys
from fractions import Fraction
from math import factorial
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E0001_cubic import AXES, PAIRS, bivector, dual, metric_lower, spinor
from A0016_geometry import blade, gamma, kernel, pairing, rref, unit


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def determinant(rows):
    a = [list(map(Fraction, row)) for row in rows]
    value = Fraction(1)
    for i in range(len(a)):
        j = next(j for j in range(i, len(a)) if a[j][i])
        if j != i:
            a[i], a[j] = a[j], a[i]
            value = -value
        pivot = a[i][i]
        value *= pivot
        for k in range(i+1, len(a)):
            scale = a[k][i]/pivot
            a[k] = [x-scale*y for x, y in zip(a[k], a[i])]
    return value


def check(z, bar):
    basis = [unit(i) for i in range(32)]
    tangent = kernel([[pairing(s, gamma(i, bar)) for s in basis] for i in AXES], 32)
    assert len(tangent) == 23
    f = []
    for i, j in PAIRS:
        spin = blade(dual(i), dual(j), z)
        f.append([metric_lower(i)*metric_lower(j)*pairing(s, spin) for s in basis])
    upper = bivector(bar)
    b = [upper[i][j] for i, j in PAIRS]
    w = [dot(values, b) for values in zip(*f)]
    eta = dot(w, z)
    y = [Fraction(v, eta) for v in w]
    assert dot(y, z) == 1
    # The factor of two in d(bar gamma^ij bar) is in the commutator blade.
    blades = [blade(i, j, bar) for i, j in PAIRS]
    dy = []
    for r in tangent:
        db = [pairing(r, v) for v in blades]
        dw = [dot(values, db) for values in zip(*f)]
        de = dot(dw, z)
        dy.append([(x - v*de)/eta for x, v in zip(dw, y)])
    assert all(dot(row, z) == 0 for row in dy)
    _, rows = rref(list(zip(*dy)), len(tangent))
    _, cols = rref(dy, 32)
    rank = len(cols)
    assert len(rows) == rank
    witness = determinant([[dy[i][j] for j in cols] for i in rows])
    assert witness
    _, augmented_cols = rref([y] + [dy[i] for i in rows], 32)
    assert len(augmented_cols) == rank+1
    return dict(eta=eta, tangent_dimension=len(tangent), rank_dY=rank,
                rank_with_Y=len(augmented_cols), row_indices=rows, column_indices=cols,
                nonzero_minor=str(witness))


def main():
    fixtures = [
        (spinor(0, 7, 1), spinor(31, 24, 1)),
        (spinor(0, 7, -2, [(3, 4, 1), (5, 8, 1), (1, 10, -1)]),
         spinor(31, 24, 3, [(3, 10, 1), (1, 4, 1)])),
    ]
    records = [check(z, bar) for z, bar in fixtures]
    # dY factors through the projective bivector in OGr(2,11).
    limit = 2*(11-2)-3
    assert limit == 15 and all(r["rank_dY"] == limit for r in records)
    # (1+N) sum_{j=0}^{15} (-N)^j in Q[N]/N^16; the shortened sum
    # has the nonzero remainder N^15, witnessed by the exterior minor.
    inverse = [(-1)**j for j in range(limit+1)]
    coeffs = [a+b for a, b in zip(inverse, [0]+inverse[:-1])]
    shortened = inverse[:-1] + [0]
    wrong = [a+b for a, b in zip(shortened, [0]+shortened[:-1])]
    assert coeffs == [1]+[0]*limit and wrong == [1]+[0]*(limit-1)+[1]
    # On a radial shell with the angular tube held fixed, Q(radial cutoff)
    # is scale zero. Omega has weight 16, P has weight 7, H_j has weight
    # -1-j, and 22-j powers of r.theta come from the Gaussian.
    shell = [(23-7) + 7 - (1+j) + (22-j) for j in range(limit+1)]
    assert shell == list(range(44, 13, -2))
    # The ordinary tree trace has d(rho) rho^45 = (1/2) d(xi) xi^22.
    # The gamma tail e^-xi sum_{k=0}^{22} xi^k/k! has derivative -density.
    tail = [Fraction(1, factorial(j)) for j in range(23)]
    assert all((j+1)*tail[j+1]-tail[j] == 0 for j in range(22))
    assert tail[-1] == Fraction(1, factorial(22))
    print(json.dumps(dict(fixtures=records, geometric_rank_bound=limit,
                          inverse_product=coeffs, omitted_last_term=wrong,
                          radial_shell_weights=shell, normalized_radial_density="xi^22 exp(-xi)/22!"),
                     indent=2))


if __name__ == "__main__":
    main()
