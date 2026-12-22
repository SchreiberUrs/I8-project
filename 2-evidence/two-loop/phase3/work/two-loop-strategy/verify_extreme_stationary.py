"""Small exact rank certificate for the extreme sixteen-factor stationary row.

The spinor is 1 + e1^e2^e3 in the split eleven-dimensional Fock basis.
Ranks modulo 1009 give the characteristic-zero upper bounds on kernels
used in the proof. No full stationary cohomology matrix is built.
"""
from collections import defaultdict
from itertools import combinations


PRIME = 1009
VECTORS = range(11)
FOUR = tuple(combinations(VECTORS, 4))
FOUR_INDEX = {indices: i for i, indices in enumerate(FOUR)}
PAIR_INDEX = {pair: i for i, pair in enumerate(combinations(VECTORS, 2))}
SPINOR_TERMS = (0, 7)


def dual(index):
    """The split metric pairs e_j with f_j and fixes the last vector."""
    return (index + 5) % 10 if index < 10 else 10


def clifford(index, mask):
    """Lower-index matrix on a Fock basis vector. {Gamma_a,Gamma_b}=2g_ab."""
    if index == 10:
        return mask, (-1) ** mask.bit_count()
    j = index % 5
    sign = (-1) ** (mask % (1 << j)).bit_count()
    occupied = (mask >> j) & 1
    if index < 5 and not occupied:
        return mask ^ (1 << j), sign
    if index >= 5 and occupied:
        return mask ^ (1 << j), 2 * sign
    return 0, 0


def centre_weight(indices):
    return sum((i in (3, 4)) - (i in (8, 9)) for i in indices)


def ward_column(indices):
    """The gamma-traceless part of F^{abcd} Gamma_ab lambda."""
    tensor = defaultdict(int)
    for ci, di in combinations(range(4), 2):
        c, d = indices[ci], indices[di]
        a, b = (j for j in indices if j not in (c, d))
        sign = (-1) ** (5 - ci - di)
        for mask in SPINOR_TERMS:
            t, x = clifford(b, mask)
            u, y = clifford(a, t)
            tensor[(c, d), u] += sign * x * y
            if a == dual(b):
                tensor[(c, d), mask] -= sign

    first_trace = defaultdict(int)
    for ((c, d), mask), value in tensor.items():
        t, x = clifford(c, mask)
        first_trace[d, t] += value * x
        t, x = clifford(d, mask)
        first_trace[c, t] -= value * x
    second_trace = defaultdict(int)
    for (d, mask), value in first_trace.items():
        t, x = clifford(d, mask)
        second_trace[t] += value * x

    # 180 times the trace component is Gamma^c z^d - Gamma^d z^c.
    z = defaultdict(int, {key: 20 * value for key, value in first_trace.items()})
    for d in VECTORS:
        for mask, value in second_trace.items():
            t, x = clifford(dual(d), mask)
            z[d, t] -= x * value
    residual = defaultdict(int, {key: 180 * value for key, value in tensor.items()})
    for (d, mask), value in z.items():
        if not value:
            continue
        for c in VECTORS:
            t, x = clifford(dual(c), mask)
            if c < d:
                residual[(c, d), t] -= value * x
            elif d < c:
                residual[(d, c), t] += value * x
    return {32 * PAIR_INDEX[cd] + mask: v % PRIME
            for (cd, mask), v in residual.items() if v % PRIME}


def lowering(indices):
    """X = f4 wedge (e1+f1) + f5 wedge (e2+f2), acting on exterior four."""
    out = defaultdict(int)
    for j, i in enumerate(indices):
        rest = indices[:j] + indices[j + 1:]
        for b, ws in ((8, (0, 5)), (9, (1, 6))):
            for w in ws:
                moves = ((b, int(i == dual(w))), (w, -int(i == dual(b))))
                for new, coefficient in moves:
                    if not coefficient or new in rest:
                        continue
                    new_indices = indices[:j] + (new,) + indices[j + 1:]
                    inversions = sum(new_indices[a] > new_indices[d]
                                     for a, d in combinations(range(4), 2))
                    out[tuple(sorted(new_indices))] += coefficient * (-1) ** inversions
    return {key: value for key, value in out.items() if value}


def lowering_square(indices):
    out = defaultdict(int)
    for middle, first in lowering(indices).items():
        for last, second in lowering(middle).items():
            out[1760 + FOUR_INDEX[last]] += first * second
    return {key: value % PRIME for key, value in out.items() if value % PRIME}


def rank(columns):
    pivots = {}
    for column in columns:
        while column:
            first = min(column)
            coefficient = column[first]
            if first not in pivots:
                unit = pow(coefficient, -1, PRIME)
                pivots[first] = {j: value * unit % PRIME for j, value in column.items()}
                break
            for j, value in pivots[first].items():
                updated = (column.get(j, 0) - coefficient * value) % PRIME
                if updated:
                    column[j] = updated
                else:
                    column.pop(j, None)
    return len(pivots)


def main():
    for weight, expected in zip(range(-2, 3), (14, 14, 1, 0, 0)):
        basis = [indices for indices in FOUR if centre_weight(indices) == weight]
        nullity = len(basis) - rank(ward_column(indices) for indices in basis)
        assert nullity == expected
        print(f"weight {weight:+d}: {len(basis)} columns, nullity <= {nullity}")
        if weight == 0:
            columns = (ward_column(i) | lowering_square(i) for i in basis)
            assert rank(columns) == len(basis)
            print("weight zero: Ward and X^2 together are injective")


if __name__ == "__main__":
    main()
