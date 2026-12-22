#!/usr/bin/env python3
"""How many independent linear conditions does the released ten-leg fixture carry?

Strategy agent B, I8 project.  Reads the public release read-only (nothing is
extracted to disk).  Usage:

    python3 -B fixture_cokernel.py <path to I8/2-evidence/order-three-code>

Inputs (all inside certificates.zip of the release):
  * order3-centered-separation.zip / morning-fixed-matrix.json.gz
        B: the 262 x 419 integer matrix of the relative contact columns
        (numerators; column denominators do not change ranks or zeros).
  * order3-centered-separation.zip / local-data.json.gz
        G: the 262 x 787 integer matrix of the unrestricted local graph
        coordinates ("binary").
  * order3-diagnostics/D2-audit.zip / d2-source-only-dual.json
        a: the released integer separating row (262 entries).

Output:
  * rank B, rank G and rank [B|G] modulo two primes (a rank modulo a prime is a
    lower bound for the rank over Q);
  * exact check that a.B = 0 on all 419 columns (integer arithmetic).

Reading.  The admissible upper space J of the order-three paper has dimension
430 = 419 relative columns + 11 lifts.  The lifts are not included here.  So
the left kernel of D(J) on the 262 tests has dimension between
262 - rank B - 11 and 262 - rank B.  With rank B = 220 this is between 31 and
42.  Membership of a 262-vector in D(J) is therefore at least 31 independent
linear conditions, of which the released row a is one.
Runtime: about half a minute, pure Python.
"""
import gzip, io, json, sys, time, zipfile

def rank_mod(rows, p):
    rows = [[x % p for x in r] for r in rows]
    rk, ncol = 0, len(rows[0])
    for c in range(ncol):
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

def main(release):
    t0 = time.time()
    z = zipfile.ZipFile(release.rstrip("/") + "/certificates.zip")
    sep = zipfile.ZipFile(io.BytesIO(z.read(
        "certificates/order3-centered-separation/order3-centered-separation.zip")))
    B = [[int(x) for x in row] for row in
         json.loads(gzip.decompress(sep.read("morning-fixed-matrix.json.gz")))["n"]]
    G = [[int(x) for x in row] for row in
         json.loads(gzip.decompress(sep.read("local-data.json.gz")))["binary"]]
    d2 = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip")))
    a = [int(x) for x in json.loads(d2.read("d2-source-only-dual.json"))["raw_integer_covector"]]
    print("shapes: B %dx%d, G %dx%d, a %d (nonzero %d)" %
          (len(B), len(B[0]), len(G), len(G[0]), len(a), sum(1 for x in a if x)))
    for p in (1000003, 2147483647):
        rB, rG = rank_mod(B, p), rank_mod(G, p)
        rBG = rank_mod([b + g for b, g in zip(B, G)], p)
        print("prime %d: rank B = %d, rank G = %d, rank [B|G] = %d; 262 - rank B = %d"
              % (p, rB, rG, rBG, 262 - rB))
    aB = [sum(ai * row[j] for ai, row in zip(a, B)) for j in range(len(B[0]))]
    print("a.B exact zeros: %d of %d" % (sum(1 for x in aB if x == 0), len(aB)))
    print("left kernel of D(J) on the 262 tests: dimension between %d and %d (lifts not included)"
          % (262 - 220 - 11, 262 - 220))
    print("seconds: %.1f" % (time.time() - t0))

if __name__ == "__main__":
    main(sys.argv[1])
