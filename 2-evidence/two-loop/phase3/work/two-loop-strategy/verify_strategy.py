"""Small exact checks for the two-loop strategy. Reads project data without running either loop."""
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
LOOP = PROJECT / "loop"
RELEASE = PROJECT.parent / "I8"
PRIME = 65537


def subspace_minor():
    sources = [
        LOOP / "two-loop-A/work/A0010-3210-extended-flag0.json",
        LOOP / "two-loop-B/work/B6-3321-thin-flag0.json",
    ]
    a, b = [json.loads(path.read_bytes()) for path in sources]
    assert a["prime"] == b["prime"] == PRIME
    assert a["flag"] == b["flag"] == [[1, 3], [2, -3], [3, 1], [-1, 2]]
    assert a["columns"] == ["h0", "h1", [0, 0, 0, 2, 2, 6, 7, 0], [0, 0, 0, 2, -2, 0, -1, 2]]
    mix_files = [LOOP / ("two-loop-" + worker + "/work/A0010_thin.py") for worker in ("A", "B")]
    common = mix_files[0].read_bytes()
    assert common == mix_files[1].read_bytes()
    assert b"mix=[[0,0,0,2,2,6,7,0],[0,0,0,2,-2,0,-1,2]]" in common
    assert set(a["summary"]) == set(b["summary"]) == {"3", "4", "5", "6"}
    row_a = [sum(term[i] for parts in a["summary"].values() for term in parts) % PRIME for i in range(4)]
    row_b = [sum(term[i] for rows in b["summary"].values() for term in rows[0]) % PRIME for i in range(4)]
    assert row_a == [0, 0, 12712, 0] and row_b == [0, 4704, 0, 0]
    minor = (row_b[1] * row_a[2] - row_b[2] * row_a[1]) % PRIME
    assert minor == 27504
    return {"3321_first": row_b, "3210_first": row_a, "det_mod_65537": minor,
            "receipts_sha256": [sha256(path.read_bytes()).hexdigest() for path in sources]}



def complete_seven_rows():
    """Use the signed per-flag field summaries in the completed seven-coordinate batch."""
    a, b = (LOOP / ("two-loop-" + name) / "work" for name in ("A", "B"))

    def read(path):
        return json.loads(path.read_bytes())

    def mod(value):
        q = Fraction(value)
        return q.numerator * pow(q.denominator, -1, PRIME) % PRIME

    def transpose_sum(vectors):
        return [sum(col) % PRIME for col in zip(*vectors, strict=True)]

    b_source = read(b / "B6-3321-full-flag0.json")
    b_proof = read(b / "B6-3321-global-minor.json")
    assert set(b_source["summary"]) == set("3456")
    b_raw = [transpose_sum(
        field for marked in b_source["summary"].values() for field in marked[k]
    ) for k in range(2)]
    assert b_raw == b_proof["full"]
    rows = [[mod(Fraction(x, b_proof["C"])) for x in r] for r in b_raw]
    b_ref = read(b / "B6-3321-GX-result-flag0.json")
    gx = [mod(Fraction(x+y+z, b_ref["C"])) for x,y,z in
          zip(b_ref["contact"], b_ref["inner_poles"], b_ref["outer_wall"], strict=True)]
    assert gx == b_ref["normalized"] == [88, PRIME-320]
    for p in [a / "A0010-contourcheck.json", a / "A0010-contourcheck-1.json"]:
        obs = read(p)
        assert any(obs["expected_mod"])
        assert all((x+y) % PRIME == 0 for x,y in zip(obs["expected_mod"],obs["observed"],strict=True))
    walls = read(a / "A0010-wallshift.json")
    for i in range(4):
        lower = read(a / f"A0010-3210-all-lower-flag{i}.json")
        pole = read(a / f"A0010-3210-GX-exchange-{i}.json")
        assert lower["flag"] == pole["flag"] and set(lower["summary"]) == set(pole["summary"]) == set("3456")
        row = transpose_sum(channel for channels in lower["summary"].values() for channel in channels)
        rows.append(row[1:])
        gx.append((row[0]+sum(sum(v) for v in pole["summary"].values())-mod(walls[i]["total"])) % PRIME)
    for i in (0,1):
        top = read(a / f"A0010-3330-reference-{i}.json")["normalized_ordered"]
        assert top == [0,0,0,PRIME-1512,0,0,0,0,0,0]
    rows.append(top[2:])
    rational = read(a / "A0010-Q3330.json")
    pieces = [Fraction(rational[k]) for k in ("regular_polynomial","ordered_inner_exchange","oriented_outer_wall")]
    assert pieces == [0,0,-36] and sum(pieces) == Fraction(rational["fixed_GX"])
    assert Fraction(rational["homogeneous"][1],) / 42 == -36
    gx.append(mod(sum(pieces)))
    assert gx == [88, PRIME-320, 37587, 42988, 3900, 11021, PRIME-36]
    # Determinant of the first four rows on h1 through h4, with pivoting.
    mat = [r[1:5] for r in rows[:4]]
    det = 1
    for c in range(4):
        pivot = next(i for i in range(c,4) if mat[i][c])
        if pivot != c:
            mat[c],mat[pivot] = mat[pivot],mat[c]
            det = -det
        scale = mat[c][c]
        det = det*scale % PRIME
        for i in range(c+1,4):
            k = mat[i][c]*pow(scale,-1,PRIME) % PRIME
            mat[i] = [(x-k*y) % PRIME for x,y in zip(mat[i],mat[c])]
    assert det == 12604
    fill = [0,57735,44664,26304,41908,0,0,0]
    assert [sum(x*y for x,y in zip(r,fill,strict=True)) % PRIME for r in rows] == gx
    assert all((2*rows[0][i]+rows[1][i]-4*rows[-1][i]) % PRIME == 0 for i in range(8))
    raw3111 = read(b / "B6-3111-all-flag0.json")
    assert set(raw3111["summary"]) == set("3456") and len(raw3111["values"]) == 48
    rx = [transpose_sum(channel for mark in raw3111["summary"].values() for channel in mark[k])
          for k in (0,1)]
    assert rx == read(b / "B6-3111-result-flag0.json")["labelled"]
    assert all((v-28089*u) % PRIME == 0 for u,v in zip(*rx,strict=True))
    assert [q[0] for q in rx] == [6018,19679]
    n = [0,12,2,8,0,-5,0,-8]
    all_rows = rows + [q[1:] for q in rx]
    all_gx = gx + [q[0] for q in rx]
    assert all((sum(x*y for x,y in zip(row,n,strict=True))-504*val) % PRIME == 0
               for row,val in zip(all_rows,all_gx,strict=True))
    b0,b1,r = rows[0],rows[1],rx[0][1:]
    det_b = (r[2]*(b0[3]*b1[1]-b0[1]*b1[3])) % PRIME
    assert det_b == 27190
    return {"field": PRIME, "four_minor": det, "all_B_minor": det_b,
            "full_reference_with_two_3111_labels": all_gx, "seven_row_fill_mod_p": fill,
            "all_minimal_fill_mod_p": {"numerator": n, "denominator": 504},
            "rational_3330_pieces": [int(v) for v in pieces]}


def nine_rational_reads():
    """Solve the complete minimal matrix and retain its exact homogeneous freedom."""
    path = LOOP / "two-loop-A/work/A0011-nine.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == "ceec39137081560777575bd0ba559b70c6285b36c1a0eaa086837803da5aec2e"
    data = json.loads(raw)
    original = [list(map(Fraction, row)) for row in data["exact_matrix"]]
    matrix = [row[:] for row in original]
    pivots = []
    for col in range(9):
        index = len(pivots)
        pivot = next((r for r in range(index, 9) if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[index], matrix[pivot] = matrix[pivot], matrix[index]
        unit = matrix[index][col]
        matrix[index] = [value / unit for value in matrix[index]]
        for r in range(9):
            if r != index:
                factor = matrix[r][col]
                matrix[r] = [x - factor*y for x, y in zip(matrix[r], matrix[index], strict=True)]
        pivots.append(col)
    assert pivots == [1, 2, 3, 4]
    free = [0, 5, 6, 7]
    kernel = []
    for j in free:
        vec = [Fraction(0) for _ in range(8)]
        vec[j] = 1
        for row, col in enumerate(pivots):
            vec[col] = -matrix[row][j]
        assert all(sum(x*y for x, y in zip(r[:8], vec, strict=True)) == 0 for r in original)
        kernel.append(vec)
    v = [Fraction(t, 504) for t in (0, 12, 2, 8, 0, -5, 0, -8)]
    assert all(sum(x*y for x, y in zip(r[:8], v, strict=True)) == r[-1] for r in original)
    raised = (-53248, 251904, 0, 0, 0, 0, 0, 0)
    change = Fraction(41, 364)
    assert sum(x*y for x, y in zip(raised, v, strict=True)) + change*raised[0] == 0
    return {"rational_minimal_ranks": [len(pivots), len(pivots)],
            "free_sextic_coordinates": free,
            "nullspace": [[str(x) for x in col] for col in kernel],
            "partial_raised_mark_h0_adjustment": str(change)}


def classical_value():
    packet = RELEASE / "2-evidence/order-three-code/certificates.zip"
    with ZipFile(packet) as z:
        source = json.loads(z.read("certificates/order3-diagnostics/ordinary-transfer/d9-mixed-result.json"))["physical_rows"]
        with ZipFile(BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip"))) as d2:
            row = json.loads(d2.read("d2-source-only-dual.json"))["raw_integer_covector"]
    value = sum(int(x) * Fraction(y) for x, y in zip(row, source, strict=True))
    signed_hash = sha256(str(value).encode("ascii")).hexdigest()
    assert len(row) == 262 and sum(int(x) != 0 for x in row) == 231
    assert value.denominator == 1 and value.numerator % 1009 == 950
    assert signed_hash == "c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1"
    loop_units = {p: (160875 * value.numerator) % p for p in (1009, 1013, 65537)}
    assert list(loop_units.values()) == [38, 454, 50582]
    return {"samples": len(row), "nonzero_coordinates": 231, "residue_mod_1009": 950,
            "conditional_loop_unit_targets": loop_units, "signed_sha256": signed_hash}


def sym_lift(a, b, u, w, v):
    """Coefficient of the polarized rank-one monomial x**a y**b in (u T**2+2w TS+v S**2)**m."""
    from math import comb, factorial
    assert (a + b) % 2 == 0
    m = (a + b) // 2
    total = Fraction(0)
    for j in range(min(a, b) + 1):
        if (a - j) % 2:
            continue
        i, k = (a - j) // 2, (b - j) // 2
        multinomial = factorial(m) // (factorial(i) * factorial(j) * factorial(k))
        total += multinomial * u**i * (2 * w)**j * v**k
    return total / comb(2 * m, a)


def gram_controls():
    from math import comb
    rank_one = [(Fraction(2, 3), Fraction(-5, 7)), (Fraction(-3), Fraction(4, 5))]
    for x, y in rank_one:
        for degree in range(0, 13, 2):
            for a in range(degree + 1):
                b = degree - a
                assert sym_lift(a, b, x*x, x*y, y*y) == x**a * y**b

    u, w, v = map(Fraction, (3, 2, 5))
    g = u*v - w*w
    assert sym_lift(2, 2, u, w, v) - u*v == -2*g/3
    assert sym_lift(2, 2, u, w, v) - w*w == g/3
    # Compare a change of loop basis (x,y) -> (x+y,y) on all even monomials.
    for degree in range(0, 13, 2):
        for a in range(degree + 1):
            b = degree - a
            assert sym_lift(a, b, u+2*w+v, w+v, v) == sum(
                comb(a, j)*sym_lift(j, degree-j, u, w, v) for j in range(a+1)
            )

    # Gaussian columns have covariance K. Each normal coordinate is independent.
    # Wick contraction gives E[uv] = nu**2 K11 K22 + 2 nu K12**2 and
    # E[w**2] = nu K11 K22 + nu (nu+1) K12**2.
    k11, k12, k22 = Fraction(2, 3), Fraction(1, 5), Fraction(4, 7)
    det_k = k11*k22 - k12*k12
    for nu in (Fraction(1), Fraction(2), Fraction(3), Fraction(7, 4)):
        uv = nu**2*k11*k22 + 2*nu*k12**2
        ww = nu*k11*k22 + nu*(nu+1)*k12**2
        assert uv - ww == nu*(nu-1)*det_k
    # K=(1/2)A^{-1}, so det K=1/(4 det A). At nu=1-2e the
    # dimension-shift factor is -e/2+e**2.
    for e in (Fraction(1, 8), Fraction(-1, 5), Fraction(1, 9)):
        nu = 1 - 2*e
        assert nu*(nu-1)/4 == -e/2 + e*e
    # Coefficient of pi in R_13(4,4,5), with common pi^(-d) measure.
    from math import factorial
    residue = (Fraction(3, 4)**2 * Fraction(1, 2) /
               (2 * Fraction(10395, 64) * factorial(3)**2 * factorial(4)))
    assert residue == Fraction(1, 997920)
    assert -residue/2 * Fraction(-2, 3) == Fraction(1, 2993760)
    return {"rank_one_lift_max_degree": 12, "two_by_two_gram": str(g),
            "normalized_first_order_factor": "-1/2", "toy_defect_over_pi": "1/2993760"}


if __name__ == "__main__":
    print(json.dumps({"lower_image": subspace_minor(), "seven_rows": complete_seven_rows(), "nine_rational": nine_rational_reads(), "classical": classical_value(), "Gram": gram_controls()}, indent=2))


