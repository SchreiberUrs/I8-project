#!/usr/bin/env python3
"""Complete detector on the released ten-leg fixture, with the eleven lifts.

Strategy agent B, I8 project, for RESPONSE-001.  Exact rational arithmetic
(fractions) plus ranks modulo primes for lower bounds.  Reads the public
release read-only; writes fixture-detector.json next to this script.

    python3 -B fixture_detector.py <path to I8/2-evidence/order-three-code>

Inputs, all inside certificates.zip of the release:
  B    262 x 419  relative contact columns        (separation zip, morning-fixed-matrix.json.gz, "n")
  G    262 x 787  unrestricted graph coordinates  (separation zip, local-data.json.gz, "binary")
  c    787        particular local solution, P = G c  (same file, "particular")
  ell   42 x 262  primitive covectors             (separation zip, morning-affine-tests.json.gz, rows[].coeff)
  a    262        released separating row         (D2-audit.zip, d2-source-only-dual.json)
  C     42 x 11   values of ell on the eleven lift columns, C = ell G upper
                  (D2-audit.zip, d2-section-columns.json, "primitive_constraint_columns";
                   the release's anatomy.py asserts this identity exactly)

What is established here.
  1. ell B = 0 exactly (integers) and rank(ell) = 42 (nonzero 42-minor modulo a prime).
  2. rank(B) >= 220 (modulo a prime).  With 1 this certifies rank_Q(B) = 220
     and that the rows of ell span the left kernel of B.
  3. D(J) on the tests is spanned by the columns of B and the eleven lift
     columns.  A row u.ell kills D(J) iff u C = 0.  So the left kernel of D(J)
     has dimension 42 - rank_Q(C), computed exactly.
  4. The released row a is u_a.ell with u_a C = 0 (exact).
  5. The image of P in the cokernel: the values of a basis of the left kernel
     on P = G c (exact rationals).
Item 3 uses C as stored in the release (exact rationals).  fixture_lifts_modp.py
recomputes C modulo a prime from the raw lift data as an independent check.
"""
import gzip, io, json, sys, time, zipfile
from fractions import Fraction as Fr
from pathlib import Path

def rank_mod(rows, p):
    rows = [[x % p for x in r] for r in rows]
    rk = 0
    for c in range(len(rows[0])):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], p - 2, p)
        rows[rk] = [(x * inv) % p for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[rk])]
        rk += 1
        if rk == len(rows):
            break
    return rk

def rref_fr(M):
    """Exact reduced row echelon form; returns (R, pivot columns)."""
    M = [row[:] for row in M]
    piv, r = [], 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv

def left_kernel(C):
    """Exact basis of {u : u C = 0} for a rational matrix C (rows x cols)."""
    n, m = len(C), len(C[0])
    # solve C^T u = 0
    Ct = [[C[i][j] for i in range(n)] for j in range(m)]
    R, piv = rref_fr(Ct)
    free = [j for j in range(n) if j not in piv]
    basis = []
    for f in free:
        u = [Fr(0)] * n
        u[f] = Fr(1)
        for row, pc in zip(R, piv):
            u[pc] = -row[f]
        basis.append(u)
    return basis, len(piv)

def primitive(v):
    """Scale a rational vector to a primitive integer vector."""
    from math import gcd
    den = 1
    for x in v:
        den = den * x.denominator // gcd(den, x.denominator)
    w = [int(x * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    return [x // g for x in w] if g else w

def main(release):
    t0 = time.time()
    z = zipfile.ZipFile(release.rstrip("/") + "/certificates.zip")
    sep = zipfile.ZipFile(io.BytesIO(z.read(
        "certificates/order3-centered-separation/order3-centered-separation.zip")))
    d2 = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip")))
    jz = lambda arc, n: json.loads(gzip.decompress(arc.read(n)) if n.endswith(".gz") else arc.read(n))
    B = [[int(x) for x in r] for r in jz(sep, "morning-fixed-matrix.json.gz")["n"]]
    raw = jz(sep, "local-data.json.gz")
    G = [[int(x) for x in r] for r in raw["binary"]]
    c = [Fr(x) for x in raw["particular"]]
    ell = [[int(x) for x in row["coeff"]] for row in jz(sep, "morning-affine-tests.json.gz")["rows"]]
    dual = jz(d2, "d2-source-only-dual.json")
    a = [int(x) for x in dual["raw_integer_covector"]]
    sec = jz(d2, "d2-section-columns.json")
    C = [[Fr(x) for x in row] for row in sec["primitive_constraint_columns"]]
    print("shapes: B %dx%d  G %dx%d  ell %dx%d  C %dx%d" %
          (len(B), len(B[0]), len(G), len(G[0]), len(ell), len(ell[0]), len(C), len(C[0])))
    assert len(ell) == 42 and len(ell[0]) == 262 and len(C) == 42 and len(C[0]) == 11

    # 1. ell B = 0 exactly; rank ell = 42
    Bt = list(zip(*B))
    zeros = sum(1 for row in ell for col in Bt if sum(x * y for x, y in zip(row, col)) == 0)
    print("1. ell.B exact zeros: %d of %d" % (zeros, 42 * len(Bt)))
    p1, p2 = 1000003, 2147483647
    r_ell = [rank_mod(ell, p) for p in (p1, p2)]
    print("   rank(ell) mod primes:", r_ell)
    # 2. rank B
    r_B = [rank_mod(B, p) for p in (p1, p2)]
    print("2. rank(B) mod primes:", r_B, " -> rank_Q(B) >= %d; with 42 independent exact left-null rows, rank_Q(B) <= %d"
          % (max(r_B), 262 - max(r_ell)))
    certified_B = zeros == 42 * len(Bt) and max(r_ell) == 42 and max(r_B) == 220
    print("   rank_Q(B) = 220 certified:", certified_B)

    # 3. left kernel of D(J): u C = 0
    N, rC = left_kernel(C)
    d = len(N)
    print("3. rank_Q(C) = %d (exact);  left kernel of D(J) on the 262 tests has dimension %d" % (rC, d))
    assert all(sum(u[i] * C[i][j] for i in range(42)) == 0 for u in N for j in range(11))

    # 4. the released row a in terms of ell
    # solve u ell = a exactly: use 42 independent columns of ell
    ellt = [[Fr(ell[i][j]) for i in range(42)] + [Fr(a[j])] for j in range(262)]   # 262 x 43 augmented
    R, piv = rref_fr(ellt)
    assert piv == list(range(42)), "a is not in the row span of ell"
    u_a = [R[i][42] for i in range(42)]
    assert all(sum(u_a[i] * ell[i][j] for i in range(42)) == a[j] for j in range(262))
    aC = [sum(u_a[i] * C[i][j] for i in range(42)) for j in range(11)]
    print("4. a = u_a.ell exactly; u_a.C zeros: %d of 11" % sum(1 for x in aC if x == 0))

    # 5. values on P = G c
    P = [sum(Fr(g) * x for g, x in zip(row, c) if g) for row in G]
    aP = sum(Fr(x) * y for x, y in zip(a, P))
    print("5. a(P): integer %s, %d digits, mod 1009 = %d, matches release value: %s"
          % (aP.denominator == 1, len(str(abs(aP.numerator))), aP.numerator % 1009, str(aP) == str(dual["value"])))
    ellP = [sum(Fr(x) * y for x, y in zip(row, P)) for row in ell]
    rows, vals = [], []
    for u in N:
        row = [sum(u[i] * ell[i][j] for i in range(42)) for j in range(262)]
        rows.append(row)
        vals.append(sum(u[i] * ellP[i] for i in range(42)))
    nonzero = sum(1 for v in vals if v != 0)
    print("   basis rows of the left kernel of D(J): %d; nonzero on P: %d" % (d, nonzero))
    # the image of P in the cokernel is a nonzero vector iff some value is nonzero;
    # the rows that vanish on P span a hyperplane of dimension d-1
    # exact check that each basis row kills B and (through C) the lifts
    killB = all(sum(Fr(col[j]) * row[j] for j in range(262)) == 0 for row in rows for col in Bt[:419:20])
    print("   basis rows kill the sampled B columns exactly:", killB)
    # express a in the basis N (coordinates of u_a)
    Nt = [[N[k][i] for k in range(d)] + [u_a[i]] for i in range(42)]
    R2, piv2 = rref_fr(Nt)
    in_span = all(pc < d for pc in piv2)
    print("   u_a lies in the span of the kernel basis:", in_span)
    out = {
        "dimension_left_kernel_DJ": d,
        "rank_C": rC,
        "rank_B_certified_220": certified_B,
        "u_basis_primitive": [[str(x) for x in primitive(u)] for u in N],
        "values_on_P": [str(v) for v in vals],
        "nonzero_values_on_P": nonzero,
        "u_a": [str(x) for x in u_a],
        "a_on_P_mod1009": aP.numerator % 1009,
        "note": "row_k = sum_i u_basis[k][i] * ell[i]; ell = rows[].coeff of morning-affine-tests.json.gz; "
                "values_on_P are for the unscaled exact basis u (pivot-normalized), not the primitive rescaling",
        "u_basis_exact": [[str(x) for x in u] for u in N],
    }
    Path(__file__).with_name("fixture-detector.json").write_text(json.dumps(out, indent=0) + "\n")
    print("seconds: %.1f" % (time.time() - t0))

if __name__ == "__main__":
    main(sys.argv[1])
