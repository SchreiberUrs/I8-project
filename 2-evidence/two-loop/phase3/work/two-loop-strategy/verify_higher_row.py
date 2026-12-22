"""Independent small arithmetic audit of the first complete higher seven-wave read."""
from fractions import Fraction
from pathlib import Path
import json

LOOP = Path(__file__).resolve().parents[2] / "loop"
A = LOOP / "two-loop-A" / "work"
B = LOOP / "two-loop-B" / "work"
P = 65537


def read(path):
    return json.loads(path.read_bytes())


def residue(x):
    v = Fraction(x)
    return v.numerator * pow(v.denominator, -1, P) % P


def det(rows):
    a = [[Fraction(x) for x in row] for row in rows]
    ans = 1
    for j in range(len(a)):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[j], a[i] = a[i], a[j]
            ans = -ans
        v = a[j][j]
        ans *= v
        for r in range(j + 1, len(a)):
            f = a[r][j] / v
            a[r] = [x - f*y for x, y in zip(a[r], a[j], strict=True)]
    return ans


def coefficient(xs, ys, degree):
    # Solve a Vandermonde by Cramer's rule. The extra angle tests cubicity.
    v = [[x**k for k in range(5)] for x in xs]
    w = [row[:] for row in v]
    for row, y in zip(w, ys, strict=True):
        row[degree] = y
    return residue(det(w) / det(v))


def main():
    new = read(A / "A0011-ten.json")
    old = read(A / "A0011-nine.json")
    assert new["prime"] == P and new["columns"] == old["columns"]
    low = [residue(x) for x in read(A / "A0011-low-mhv.json")["low_first_velocity_MHV"]]
    summed = low + [0] * (10-len(low))
    assert len(summed) == 10
    for mark in (4, 5, 6):
        raw = read(A / f"A0011-higher-3321-k1-B0-mark{mark}.json")
        grouped = {}
        assert len(raw["values"]) == 30
        for idx, v in raw["values"].items():
            t, spectator = map(int, idx.split("/"))
            assert spectator != mark and len(v["inner"]) == 10
            values = list(v["contact"]) + [sum(residue(x) for x in v["inner"])]
            acc = grouped.setdefault(t, [0]*10)
            for j, x in enumerate(values):
                acc[j] += residue(x)
        xs = sorted(grouped)
        assert len(xs) == 5
        coeffs = []
        for ys in zip(*(grouped[t] for t in xs), strict=True):
            assert coefficient(xs, ys, 4) == 0
            coeffs.append(coefficient(xs, ys, 2 if mark == 6 else 1))
        assert coeffs == raw["projected"]
        summed = [(x+y) % P for x, y in zip(summed, coeffs, strict=True)]
    wall = Fraction(read(A / "A0011-wall-audit.json")["total"])
    assert wall == 4096
    row = summed[:8] + [(sum(summed[8:]) + residue(wall)) % P]
    assert row == new["full_first_higher"] and row[0] == 28673
    oldrows = dict(zip(old["rows"], old["exact_matrix"], strict=True))
    assert all(Fraction(r[0]) == 0 for r in oldrows.values())
    allrows = {**oldrows, "higher": row}
    cols = [new["columns"].index(c) for c in new["minor_columns"]]
    minor = [[residue(allrows[k][j]) for j in cols] for k in new["minor_rows"]]
    assert residue(det(minor)) == new["minor_det"] == 28900
    fill = [Fraction(x) for x in old["candidate_fill"]]
    assert all(sum(Fraction(x)*v for x,v in zip(r[:8],fill,strict=True)) == Fraction(r[8]) for r in oldrows.values())
    residual = (row[8] - sum(x*residue(v) for x,v in zip(row[:8],fill,strict=True))) % P
    shift = residual * pow(row[0], -1, P) % P
    assert (residual, shift) == (15409, 12830)
    printed = read(B / "B7-five-one-mark-4-check.json")
    middle = printed["adjacent"]
    assert middle["2"]-middle["1"]-middle["3"] == printed["exact_lower"] == 2
    print("New complete row", row)
    print("Five-column minor, residual, h0 adjustment modulo", P, (28900, residual, shift))
    print("Five-soft pattern four Euler lower bound", 2)


if __name__ == "__main__":
    main()

