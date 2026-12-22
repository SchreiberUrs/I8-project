"""Exact 11D pure-spinor tangent ranks and vertical contractions of the T form.

The spin module is the exterior algebra of five Witt modes. No loop amplitude
is evaluated. The row calculations use rational Gaussian elimination.
"""
from fractions import Fraction as Q
from itertools import combinations
import json


DIM = 32
MODES = 5
BLADES = list(combinations(range(11), 2))


def unit(i):
    return [int(j == i) for j in range(DIM)]


def sign(parity):
    return -1 if parity % 2 else 1


def gamma(i, vector):
    if i == 10:
        return [sign(j.bit_count()) * value for j, value in enumerate(vector)]
    bit = 1 << (i % MODES)
    create = i < MODES
    out = [0] * DIM
    for j, value in enumerate(vector):
        if bool(j & bit) != create:
            out[j ^ bit] = sign((j & (bit-1)).bit_count()) * value
    return out


def pair_sign(a):
    b = (DIM-1) ^ a
    grade = a.bit_count()
    crossings = sum((b & ((1 << i) - 1)).bit_count() for i in range(MODES) if a & (1 << i))
    return sign(grade * (grade+1) // 2 + crossings)


PAIR_SIGNS = [pair_sign(a) for a in range(DIM)]


def pairing(a, b):
    return sum(k * x * b[(DIM-1) ^ i] for i, (k, x) in enumerate(zip(PAIR_SIGNS, a)) if x)


def blade(i, j, v):
    ab = gamma(i, gamma(j, v))
    ba = gamma(j, gamma(i, v))
    return [x-y for x, y in zip(ab, ba)]


def sum_scaled(a, b, k):
    return [x + k*y for x, y in zip(a, b)]


def rref(matrix, cols):
    rows = [list(map(Q, row)) for row in matrix if any(row)]
    pivots = []
    for j in range(cols):
        k = len(pivots)
        pivot = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][j]
        rows[k] = [v / scale for v in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[j]:
                rows[i] = sum_scaled(row, rows[k], -row[j])
        pivots.append(j)
        if len(pivots) == len(rows):
            break
    return rows[:len(pivots)], pivots


def kernel(matrix, cols):
    rows, pivots = rref(matrix, cols)
    result = []
    for j in range(cols):
        if j in pivots:
            continue
        vector = [0] * cols
        vector[j] = 1
        for row, i in zip(rows, pivots):
            vector[i] = -row[j]
        result.append(vector)
    return result


def linear_combination(coefficients, basis):
    return [sum(a*x for a, x in zip(coefficients, column) if a) for column in zip(*basis)]


def fixture(z):
    basis = [unit(i) for i in range(DIM)]
    single = [gamma(i, z) for i in range(11)]
    bilinears = [blade(i, j, z) for i, j in BLADES]
    assert all(pairing(z, x) == 0 for x in single)
    tangent = kernel([[pairing(v, x) for v in basis] for x in single], DIM)
    B = [pairing(z, x) for x in bilinears]
    if not any(B):
        return dict(tangent_dimension=len(tangent), cartan=True)
    i = next(j for j, b in enumerate(B) if b)
    dB = [[2 * pairing(v, x) for v in tangent] for x in bilinears]
    horizontal = [[B[i]*b-B[j]*a for a, b in zip(dB[i], row)] for j, row in enumerate(dB)]
    d = len(tangent)
    vertical = [linear_combination(coeffs, tangent) for coeffs in kernel(horizontal, d)]
    u = [pairing(z, x) for x in tangent]
    C = [[pairing(x, y) for y in tangent] for x in tangent]

    def contract_three(v):
        uv = pairing(z, v)
        Cv = [pairing(v, x) for x in tangent]
        return [uv*C[a][b]-u[a]*Cv[b]+u[b]*Cv[a] for a, b in combinations(range(d), 2)]

    # The form part of T is (bar-lambda r)(rr), proportional to u wedge C.
    vertical_contractions = [contract_three(v) for v in vertical]
    contraction_rank = len(rref(vertical_contractions, d*(d-1)//2)[1])
    assert any(any(contract_three(v)) for v in tangent)
    affine_rank = len(rref(dB, d)[1])
    projective_rank = d-len(vertical)
    assert (d, affine_rank, projective_rank) == (23, 16, 15)
    return dict(tangent_dimension=d, affine_bivector_differential_rank=affine_rank,
                projective_bivector_differential_rank=projective_rank,
                projective_vertical_dimension=len(vertical),
                T_nonzero=True, rank_of_vertical_T_contractions=contraction_rank,
                T_is_horizontal=contraction_rank == 0)


def run():
    e, v = unit(0), unit(7)
    spin_frames = [sum_scaled(e, v, a) for a in (1, -2, 3)]
    for j, parameters in enumerate(((), ((3, 4, 1), (1, 10, -2)), ((0, 4, 2), (6, 8, -1), (3, 10, 1)))):
        for i, k, a in parameters:
            z = spin_frames[j]
            spin_frames[j] = sum_scaled(z, blade(i, k, z), a)
    cartan = fixture(e)
    assert cartan == dict(tangent_dimension=26, cartan=True)
    dotted = [fixture(z) for z in spin_frames]
    assert dotted[0] == dotted[1] == dotted[2]
    # Along a transverse pure-spinor line the projective bivector is fixed
    # and its scale is precisely linear, including the first singular point.
    first = [pairing(spin_frames[0], blade(i, j, spin_frames[0])) for i,j in BLADES]
    for a in (-3, -1, 0, 2, 7):
        z = sum_scaled(e, v, a)
        assert [pairing(z, blade(i, j, z)) for i,j in BLADES] == [a*x for x in first]
    return dict(cartan=cartan, smooth_fixtures=dotted, affine_normal_line_exact_scalings=5,
                pure_spinor_dimension=23, normal_projective_fiber_dimension=6,
                isotropic_two_plane_dimension=2*(11-2)-3)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

