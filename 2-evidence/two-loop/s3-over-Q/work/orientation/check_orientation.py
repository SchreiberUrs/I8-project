"""Replay the external sign controls without reading S3 output or importing its package.

Run in WSL with nice -n 19 taskset -c 0 python3 -IB check_orientation.py.
All inputs are read-only. The optional D9 argument is a path to its released ZIP.
"""
import ast
import hashlib
import json
import struct
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
WORK = HERE.parent
STAGES = WORK / "strategy/agent-B/stages"
PACKAGE = STAGES / "package-v1.1"
PRIME = 67108859
CLASSICAL_PRIME = 2147483629


def npy_values(raw, dtype, shape, entry_format):
    assert raw[:8] == b"\x93NUMPY\x01\x00"
    offset = 10 + int.from_bytes(raw[8:10], "little")
    header = ast.literal_eval(raw[10:offset].decode("ascii").strip())
    assert header == {"descr": dtype, "fortran_order": False, "shape": shape}
    return tuple(value for value, in struct.iter_unpack(entry_format, raw[offset:]))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def bf(t, v, p, a):
    return dot(p, t) * dot(a, v) - dot(p, v) * dot(a, t)


def check_packets():
    frames = npy_values((PACKAGE / "released_tests.npy").read_bytes(), "|i1", (262, 8, 8), "b")
    hs = [frames[j * 8:j * 8 + 4] for j in range(8)]
    for row in range(262):
        assert all(frames[row * 64 + j * 8:row * 64 + j * 8 + 4] == h for j, h in enumerate(hs))
    H = tuple(map(sum, zip(*hs)))
    t = (0, 0, 0, 0, 1)
    kminus = tuple(-x for x in H) + (-1,)
    # g on covectors, g^(-t) on vectors. Both matrices are involutions.
    def gc(p):
        return tuple(p[i] - H[i] * p[4] for i in range(4)) + (-p[4],)

    def gv(v):
        return v[:4] + (-v[4] - dot(H, v[:4]),)

    axes = [tuple(int(i == j) for i in range(5)) for j in range(4)]
    assert gc(t) == kminus and gc(kminus) == t
    assert all(gc(h + (0,)) == h + (0,) for h in hs)
    assert all(dot(gc(a), gv(v)) == dot(a, v) for a, v in product(axes + [t], repeat=2))

    first = []
    second = []
    for i, x in enumerate(axes):
        outx = x[:4] + (-dot(H, x[:4]),)
        assert outx == gv(x) and dot(kminus, outx) == 0
        # Horizontal part of [exp(H.y) d_z, V_+] is x, vertical part is -H.x.
        assert outx == tuple(x[j] - dot(H, x[:4]) * t[j] for j in range(5))
        for j, a in enumerate(axes):
            v1 = bf(t, x, kminus, a)
            v2 = bf(t, outx, t, a)
            assert (v1, v2) == (-int(i == j), int(i == j))
            first.append(v1)
            second.append(v2)
    s1, s2 = sum(first), sum(second)
    assert (Fraction(s2 - s1, 8), Fraction(s2 + s1, 8)) == (1, 0)
    print("H =", H, "| BF blocks = -I4,+I4 | ordinary identity =", (s2-s1)//8,
          "| even control =", (s2+s1)//8)


def check_ward():
    # Q_b mu(x) is represented by -i_x b. The first mu is odd.
    # K(mu,gamma)=A and K(gamma,mu)=B, multiplying the horizontal pairing.
    tests = wrong = 0
    for i, j in combinations(range(4), 2):
        b = [[int(r == i and s == j) - int(r == j and s == i)
              for s in range(4)] for r in range(4)]
        for u, v in product(range(4), repeat=2):
            def residual(A, B):
                return B * (-b[u][v]) - A * (-b[v][u])
            assert residual(-1, 1) == 0
            wrong += residual(1, 1) != 0
            tests += 1
    assert (tests, wrong) == (96, 12)
    print("Ward controls =", tests, "| failures with equal block signs =", wrong)


def residue(q, p):
    return q.numerator * pow(q.denominator, -1, p) % p


def check_classical(archive):
    mixed = (WORK / "audit-twisted/replay/d9/d9-mixed-result.json").read_bytes()
    assert hashlib.sha256(mixed).hexdigest() == "43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc"
    if archive:
        with ZipFile(archive) as z:
            assert z.read("d9-mixed-result.json") == mixed
    rows = [Fraction(s) for s in json.loads(mixed)["physical_rows"]]
    with ZipFile(PACKAGE / f"detector_{PRIME}.npz") as z:
        pv = npy_values(z.read("P.npy"), "<i8", (262,), "<q")
    assert tuple(residue(q, PRIME) for q in rows) == pv
    seen = set()
    for path in sorted(STAGES.glob("rows_*.json")) + sorted((STAGES / "pi1").glob("rows_*.json")):
        for rec in json.loads(path.read_bytes()):
            r = rec["row"]
            assert r not in seen
            seen.add(r)
            y = residue(rows[r], CLASSICAL_PRIME)
            assert rec["released"] == y
            assert (rec["first_kind"], rec["second_kind"]) == ((-4*y) % CLASSICAL_PRIME,
                                                                 4*y % CLASSICAL_PRIME)
    assert seen == set(range(262))
    print("Classical rows =", len(seen), "| package detector P agrees on", len(pv),
          "| D9 row 0 =", rows[0], "| S0b ratios = -4,+4")


if __name__ == "__main__":
    if (HERE / "inbox/STOP").exists():
        raise SystemExit("STOP present")
    check_ward()
    check_packets()
    check_classical(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
