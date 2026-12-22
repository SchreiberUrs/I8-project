"""Exact tensor check for Cederwall 1001.0112 (2.4)-(2.5).

All coefficients are integers or fractions. Run with Python -B from any
directory. This script writes only to stdout. Its one project dependency is
Track A's read-only Witt Clifford frame. No pure-spinor integral is simulated.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

TRACKS = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True
sys.path.insert(0, str(TRACKS / "two-loop-A" / "work"))
from A0016_geometry import blade, gamma, pairing, rref, sum_scaled, unit

AXES = range(11)
PAIRS = list(combinations(AXES, 2))
FRAME = [[int(i == j) for j in AXES] for i in AXES]


def dual(i):
    return (i + 5) % 10 if i < 10 else i


def metric_lower(i):
    # The anticommutator of creation and contraction is one, i.e. g^i,i+5=1/2.
    return 2 if i < 10 else 1


def inner_covectors(left, right):
    return sum(Fraction(left[i] * right[dual(i)], metric_lower(i)) for i in AXES)


def spinor(first, second, multiple, shears=()):
    vector = sum_scaled(unit(first), unit(second), multiple)
    for i, j, amount in shears:
        assert dual(i) != j and i != j
        vector = sum_scaled(vector, blade(i, j, vector), amount)
    assert all(pairing(vector, gamma(i, vector)) == 0 for i in AXES)
    return vector


def bivector(vector):
    # The scalar metric contribution to gamma^i gamma^j pairs to zero.
    return [[pairing(vector, gamma(i, gamma(j, vector))) for j in AXES] for i in AXES]


def determinant(rows):
    """Bareiss elimination over Z, including the row-interchange sign."""
    a = [row[:] for row in rows]
    sign, old = 1, 1
    for k in range(len(a) - 1):
        pivot = next((r for r in range(k, len(a)) if a[r][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                numerator = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                a[i][j], remainder = divmod(numerator, old)
                assert remainder == 0
        old = a[k][k]
    return sign * a[-1][-1]


def laplace_sign(i, j):
    return (-1) ** (i + j - 1)


def nine_slots(bar):
    # The annihilator of T_bar with respect to the charge pairing is spanned
    # by gamma^a bar. On the smooth locus these give nine independent test slots.
    candidates = [gamma(i, bar) for i in AXES]
    _, pivots = rref(list(zip(*candidates)), 11)
    assert len(pivots) == 9
    return [candidates[i] for i in pivots]


def lower_bivector(upper):
    return [[metric_lower(i) * metric_lower(j) * upper[dual(i)][dual(j)]
             for j in AXES] for i in AXES]


def raw_cubic_kernel(lower, bar_upper):
    """Both R0 factors are contracted, retaining both ordered Lorentz sums."""
    eta = sum(lower[a][b] * bar_upper[a][b] for a in AXES for b in AXES)
    assert eta != 0
    result = [[Fraction(sum(lower[a][b] * bar_upper[a][i] * bar_upper[b][j]
                            for a in AXES for b in AXES), eta ** 2)
               for j in AXES] for i in AXES]
    assert all(2 * eta * result[i][j] == bar_upper[i][j] for i in AXES for j in AXES)
    return eta, result


def exterior_read(covectors, kernel, ell):
    """Alternation in eleven external vector indices of the R0 R0 symbol.

    The raw tensor is already alternating in its first two and last nine
    slots. The normalized projector therefore has 55 signed shuffles.
    """
    pulled = [[sum(u[a] * ell[a][s] for a in AXES) for s in range(9)] for u in covectors]
    value = Fraction(0)
    for i, j in PAIRS:
        k = sum(covectors[i][a] * kernel[a][b] * covectors[j][b]
                for a in AXES for b in AXES if covectors[i][a] and covectors[j][b])
        if k:
            minor = determinant([row for n, row in enumerate(pulled) if n not in (i, j)])
            value += laplace_sign(i, j) * k * minor
    return value / len(PAIRS)


def wedge(left, right):
    """Independent component exterior algebra on increasing multi-indices."""
    out = {}
    for a, value in left.items():
        for b, weight in right.items():
            if set(a).isdisjoint(b):
                sign = (-1) ** sum(i > j for i in a for j in b)
                ix = tuple(sorted(a + b))
                out[ix] = out.get(ix, 0) + sign * value * weight
    return {k: v for k, v in out.items() if v}


def as_form(rows):
    out = {(): 1}
    for u in rows:
        out = wedge(out, {(i,): u[i] for i in AXES if u[i]})
    return out


def component(c, k2, k3):
    f2 = wedge(as_form([k2]), as_form(c[1]))
    f3 = wedge(as_form([k3]), as_form(c[2]))
    return wedge(wedge(as_form(c[0]), f2), f3).get(tuple(AXES), 0)


def compare(z, bar, theta_bar, k, c):
    m = lower_bivector(bivector(z))
    eta, kernel = raw_cubic_kernel(m, bivector(bar))
    slots = nine_slots(theta_bar)
    ell = [[pairing(z, gamma(a, v)) for v in slots] for a in AXES]
    hodge = {(i, j): laplace_sign(i, j) * determinant(
        [ell[n] for n in AXES if n not in (i, j)]) for i, j in PAIRS}
    i, j = next((a, b) for a, b in PAIRS if m[a][b])
    top = Fraction(hodge[i, j], m[i][j])
    assert top and all(hodge[a, b] == top * m[a][b] for a, b in PAIRS)

    physical, gauges = [], []
    for n in range(3):
        order = [(n + i) % 3 for i in range(3)]
        fields = [c[i] for i in order]
        k2, k3 = [k[i] for i in order[1:]]
        ck = exterior_read([k2, k3] + sum(fields, []), kernel, ell)
        cjs = component(fields, k2, k3)
        assert cjs and ck / (cjs * top) == Fraction(-1, 220)
        physical.append({"component": cjs, "pure": str(ck)})
        for which in range(3):
            pure_gauge = [list(f) for f in fields]
            # Retain two independent transverse slots of the chosen polarization.
            pure_gauge[which][0] = k[order[which]]
            val = exterior_read([k2, k3] + sum(pure_gauge, []), kernel, ell)
            assert val == component(pure_gauge, k2, k3) == 0
            gauges.append(str(val))

    # Mutation: omit the second R0 denominator in the raw two-R0 symbol.
    # It changes the homogeneity under an independent rescaling of bar lambda.
    mutated = [[eta * x for x in row] for row in kernel]
    wrong = exterior_read([k[1], k[2]] + sum(c, []), mutated, ell)
    assert wrong != Fraction(physical[0]["pure"]) and wrong == eta * Fraction(physical[0]["pure"])
    return dict(eta=eta, top_minor_over_M=str(top), nonzero_minors=sum(bool(x) for x in hodge.values()),
                minors_checked=len(hodge), cyclic=physical, gauge_zero_count=len(gauges),
                wrong_denominator_read=str(wrong))


def main():
    changes = [(3, 4, 1), (1, 10, -1), (5, 8, 1), (0, 7, 1), (4, 10, 1),
               (2, 3, -1), (5, 9, 1), (1, 3, 1), (6, 10, -1), (0, 4, 1)]
    z0 = spinor(0, 7, 1)
    z1 = spinor(0, 7, -2, changes)
    bar0 = spinor(31, 24, 1)
    bar1 = spinor(31, 24, 3, [(3, 10, 1), (1, 4, 1), (0, 2, -1), (5, 8, 1)])
    k = [[-a-b for a, b in zip(FRAME[0], FRAME[1])], FRAME[0], FRAME[1]]
    c = [[FRAME[i] for i in ids] for ids in ((2, 3, 4), (6, 7, 8), (5, 9, 10))]
    assert all(sum(x) == 0 for x in zip(*k))
    assert all(inner_covectors(v, v) == 0 for v in k)
    assert all(inner_covectors(v, u) == 0 for v, cs in zip(k, c) for u in cs)
    bscaled = [2 * x for x in bar1]
    setups = [(z0, bar0, bar0), (z1, bar0, bar0), (z1, bar1, bar0),
              (z1, bscaled, bar0), (z1, bar1, bar1)]
    records = [compare(z, b, theta_b, k, c) for z, b, theta_b in setups]
    assert records[1]["cyclic"] == records[2]["cyclic"] == records[3]["cyclic"]
    assert Fraction(records[3]["wrong_denominator_read"]) == 4 * Fraction(records[2]["wrong_denominator_read"])
    assert max(r["nonzero_minors"] for r in records) >= 10
    print(json.dumps(dict(sector="r=0 R0/R0 three-form cubic, alternating Lorentz tensor",
                          normalized_ratio="-1/220", order="k2,k3,C1,C2,C3",
                          convention="epsilon(0,...,10)=+1; forms in decomposable-slot convention",
                          frames=records), indent=2))


if __name__ == "__main__":
    main()
