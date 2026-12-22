"""Exact four-particle Ward ranks and transverse rotations at the A13 fixtures.

Only one-particle Clifford matrices and polynomial mass data are evaluated.
Run from any directory with Python 3.10+ and the standard library.
"""
from fractions import Fraction
from pathlib import Path
import hashlib
import json


SIZE = 32
INPUT = Path(__file__).with_name("A0013-quartic-shape.json")


def diagonal(value):
    return [{i: value} if value else {} for i in range(SIZE)]


def oscillator(bit, square):
    """Exterior multiplication plus square times contraction on five modes."""
    rows = [{} for _ in range(SIZE)]
    for j in range(SIZE):
        lower = j & ((1 << bit) - 1)
        sign = (-1) ** lower.bit_count()
        if j & (1 << bit):
            sign *= square
        rows[j ^ (1 << bit)][j] = sign
    return rows


def combine(*terms):
    rows = [{} for _ in range(SIZE)]
    for coefficient, matrix in terms:
        for row, source in zip(rows, matrix):
            for j, value in source.items():
                row[j] = row.get(j, 0) + coefficient * value
    return [{j: v for j, v in row.items() if v} for row in rows]


def multiply(left, right):
    rows = [{} for _ in range(SIZE)]
    for row, source in zip(rows, left):
        for k, first in source.items():
            for j, second in right[k].items():
                row[j] = row.get(j, 0) + first * second
    return [{j: v for j, v in row.items() if v} for row in rows]


def commutator(left, right, sign=-1):
    return combine((1, multiply(left, right)), (sign, multiply(right, left)))


def rank(rows):
    """Sparse Gaussian elimination over Q, including rectangular stacks."""
    pivots = {}
    for source in rows:
        row = {j: Fraction(v) for j, v in source.items()}
        while row:
            j = min(row)
            coefficient = row[j]
            if j not in pivots:
                pivots[j] = {k: v / coefficient for k, v in row.items()}
                break
            for k, v in pivots[j].items():
                row[k] = row.get(k, 0) - coefficient * v
                if not row[k]:
                    del row[k]
    return len(pivots)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] - a[2] * b[2]


def run():
    raw = INPUT.read_bytes()
    data = json.loads(raw)
    zero = diagonal(0)
    hard = [oscillator(0, 1), oscillator(1, 1), oscillator(2, -1)]
    normal = [oscillator(3, 1), oscillator(4, 1),
              [{j: (-1) ** j.bit_count()} for j in range(SIZE)]]
    generators = hard + normal
    gram = [1, 1, -1, 1, 1, 1]
    for i, left in enumerate(generators):
        for j, right in enumerate(generators):
            assert commutator(left, right, 1) == diagonal(2 * gram[i] if i == j else 0)
    rotations = [multiply(normal[i], normal[(i + 1) % 3]) for i in range(3)]
    for i, rotation in enumerate(rotations):
        assert commutator(rotation, rotations[(i + 1) % 3]) == combine((-2, rotations[(i + 2) % 3]))
        assert rank(rotation) == SIZE

    checks = []
    mass_rows = []
    for fixture in data["checks"]:
        momenta = fixture["momenta"]
        assert len(momenta) == 4 and not any(map(sum, zip(*momenta)))
        slashes = [combine(*zip(p, hard)) for p in momenta]
        assert combine(*[(1, matrix) for matrix in slashes]) == zero
        for i, first in enumerate(slashes):
            assert multiply(first, first) == zero
            for j, second in enumerate(slashes):
                assert commutator(first, second, 1) == diagonal(2 * dot(momenta[i], momenta[j]))
            for rotation in rotations:
                assert commutator(rotation, first) == zero
        single_ranks = [rank(matrix) for matrix in slashes]
        total_rank = rank([row for matrix in slashes for row in matrix])
        assert single_ranks == [16] * 4 and total_rank == 32
        clifford_rank = sum(single_ranks)
        joint_dimension = 2 ** (clifford_rank // 2 - total_rank)
        assert joint_dimension == 1

        s, t, u = [2 * dot(momenta[0], p) for p in momenta[1:]]
        assert [s, t, u] == fixture["s_t_u"] and s + t + u == 0
        sigma = s*s + t*t + u*u
        stu = s*t*u
        basis = [sigma**5, sigma**2 * stu**2]
        assert basis == fixture["basis"]
        mass_rows.append(basis)
        # The symmetrized bilinear pairing with one normal-count insertion has
        # value y times this sum. y=1-x^2 has Laurent coefficient -1/4.
        partitions = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]
        coefficient = sum(dot(momenta[i], momenta[j]) * dot(momenta[k], momenta[l])
                          for i, j, k, l in partitions)
        assert coefficient * 4 == sigma
        raw_poles = [-Fraction(coefficient * scale, 4)
                     for scale in (sigma**4, sigma * stu**2)]
        assert raw_poles == [-Fraction(x, 16) for x in basis]
        checks.append(dict(momenta=momenta, pair_masses=[s, t, u],
                           one_leg_ranks=single_ranks, diagonal_charge_rank=total_rank,
                           total_clifford_rank=clifford_rank, joint_kernel_dimension=joint_dimension,
                           rotation_commutators_with_four_slashes=12,
                           coefficient_rows_for_two_raw_plane_contacts=[str(x) for x in raw_poles]))
    (a, b), (c, d) = mass_rows[:2]
    det = a*d - b*c
    assert det == int(data["first_two_rows_determinant"]) != 0
    return dict(input_sha256=hashlib.sha256(raw).hexdigest(),
                arithmetic="Integer Clifford identities and Gaussian elimination over Q",
                clifford_generators=6, clifford_anticommutators=36,
                transverse_spin_commutators=3, transverse_spin_cyclic_coefficient=-2,
                tests=checks, first_two_mass_rows_determinant=str(det),
                first_two_raw_contact_rows_determinant=str(Fraction(det, 16**2)),
                meaning="Kinematic Ward kernels only. No loop integral or complete four-particle amplitude evaluated.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

