"""Exact small exterior-algebra controls for the fixed-plane 3330 soft test."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement


def sign(a, b):
    swaps = sum((b & ((1 << i) - 1)).bit_count() for i in range(8) if (a >> i) & 1)
    return (-1) ** swaps


def wedge(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            if not a & b:
                mask = a | b
                result[mask] = result.get(mask, 0) + sign(a, b) * x * y
    return {a: v for a, v in result.items() if v}


def masks(j):
    return [sum(1 << i for i in entries) for entries in combinations(range(8), j)]


def omega(direction):
    # S_7 = exterior algebra on three creation generators. Omega = Clifford times spin metric.
    form = {}
    for j in range(8):
        state = 7 ^ j
        deg = state.bit_count()
        coeff = (-1) ** (deg * (deg + 1) // 2) * sign(state, j)
        if direction == 6:
            i = state
            coeff *= (-1) ** deg
        else:
            bit = 1 << (direction % 3)
            if direction < 3:
                if state & bit:
                    continue
                i = state | bit
                coeff *= sign(bit, state)
            else:
                if not state & bit:
                    continue
                i = state ^ bit
                coeff *= sign(bit, i)
        if i < j:
            form[(1 << i) | (1 << j)] = coeff
    return form


def nullspace(rows, degree):
    columns = masks(degree)
    basis = {}
    for row in rows:
        work = {m: Fraction(v) for m, v in row.items() if v}
        for pivot, leading in basis.items():
            mul = work.get(pivot, 0)
            if mul:
                for m, v in leading.items():
                    work[m] = work.get(m, 0) - mul * v
        work = {m: v for m, v in work.items() if v}
        if work:
            pivot = next(m for m in columns if m in work)
            basis[pivot] = {m: v / work[pivot] for m, v in work.items()}
    kernel = []
    for free in columns:
        if free in basis:
            continue
        vector = {free: Fraction(1)}
        for pivot, row in reversed(basis.items()):
            x = -sum(v * vector.get(m, 0) for m, v in row.items() if m != pivot)
            if x:
                vector[pivot] = x
        kernel.append(vector)
    return kernel


def complement(wave):
    return {255 ^ m: x * sign(255 ^ m, m) for m, x in wave.items()}


def check(name, directions):
    tangents = [omega(i) for i in directions]
    exterior2 = [{mask: 1} for mask in masks(2)]
    missing4 = [wedge(a, v) for a in tangents for v in exterior2]
    missing6 = [wedge(wedge(a, b), c) for a, b, c in combinations_with_replacement(tangents, 3)]
    phys4 = list(map(complement, nullspace(missing4, 4)))
    phys6 = list(map(complement, nullspace(missing6, 6)))
    pivot = None
    for i, left in enumerate(phys4):
        for j, middle in enumerate(phys6):
            pair = wedge(left, middle)
            for k, right in enumerate(phys6[j:], j):
                result = wedge(pair, right).get(255, 0)
                if result:
                    pivot = (i, j, k, result)
                    break
            if pivot:
                break
        if pivot:
            break
    print(name, "allowed degrees 4,6", len(phys4), len(phys6), "q8 pivot", pivot)
    return len(phys4), len(phys6), pivot


if __name__ == "__main__":
    for name, directions, expected in [
        ("H11", range(7), (0, 21)), ("H10", range(6), (1, 22)),
        ("H9", (1, 2, 4, 5, 6), (3, 23)), ("H6", (0, 3), (25, 26)),
    ]:
        dim4, dim6, pivot = check(name, directions)
        assert (dim4, dim6) == expected
        assert bool(pivot) == bool(dim4)

