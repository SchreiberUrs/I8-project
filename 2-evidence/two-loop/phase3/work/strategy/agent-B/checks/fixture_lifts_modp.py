#!/usr/bin/env python3
"""Independent modular replay of the eleven lift columns on the released fixture.

Strategy agent B, I8 project, for RESPONSE-001.  fixture_detector.py takes the
42 x 11 matrix C = ell.G.upper from the release file d2-section-columns.json.
Here C is recomputed modulo a prime from the raw data, following the
construction in the release's certificates/order3-H6/anatomy.py:

    K        787 x 364   homogeneous local coordinates (gram-affine-matrix-cert.json)
    parent   364 x 787   raw local graph table on the parents (local-data.json.gz)
    offsets  787 x 11    local scalar lifts (d2-section-columns.json)
    traces   364 x 11    = -(words . lift numerators) / (8 den)   (d2-spin-rows, d2-unit-lifts)
    coord    = (parent K)^(-1) (traces - parent offsets)
    upper    = offsets + K coord                                   787 x 11
    C'       = ell G upper                                         42 x 11

Checks, all modulo p = 67108859:
  * C' == C (the stored matrix);
  * a G upper == 0 for the released row a (eleven zeros);
  * rank of [B | G upper] on the 262 tests, hence 262 - rank = dimension of the
    left kernel of D(J) (a rank modulo p is a lower bound over Q; together with
    the 32 exact kernel rows of fixture_detector.py it is exact).

    python3 -B fixture_lifts_modp.py <path to I8/2-evidence/order-three-code>
"""
import gzip, io, json, sys, time, zipfile
from fractions import Fraction as Fr
import numpy as np

P = 67108859            # prime below 2^26, so that 787 products fit in int64

def is_prime(n):
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True

def fmod(x):
    x = Fr(x)
    return (x.numerator % P) * pow(x.denominator % P, P - 2, P) % P

def arr(rows, conv=lambda v: int(v) % P):
    return np.array([[conv(v) for v in r] for r in rows], dtype=np.int64)

def mm(A, B):
    return (A @ B) % P

def solve(A, R):
    """Solve A X = R modulo P for square invertible A."""
    n = A.shape[0]
    M = np.concatenate([A % P, R % P], axis=1).astype(np.int64)
    for c in range(n):
        piv = c + int(np.nonzero(M[c:, c])[0][0])
        if piv != c:
            M[[c, piv]] = M[[piv, c]]
        M[c] = (M[c] * pow(int(M[c, c]), P - 2, P)) % P
        f = M[:, c].copy()
        f[c] = 0
        M = (M - np.outer(f, M[c])) % P
    return M[:, n:]

def rank(M):
    M = (M % P).astype(np.int64).copy()
    rk = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[rk:, c])[0]
        if nz.size == 0:
            continue
        piv = rk + int(nz[0])
        if piv != rk:
            M[[rk, piv]] = M[[piv, rk]]
        M[rk] = (M[rk] * pow(int(M[rk, c]), P - 2, P)) % P
        f = M[:, c].copy()
        f[rk] = 0
        M = (M - np.outer(f, M[rk])) % P
        rk += 1
        if rk == M.shape[0]:
            break
    return rk

def main(release):
    t0 = time.time()
    assert is_prime(P) and 787 * (P - 1) ** 2 < 2 ** 63
    z = zipfile.ZipFile(release.rstrip("/") + "/certificates.zip")
    sep = zipfile.ZipFile(io.BytesIO(z.read(
        "certificates/order3-centered-separation/order3-centered-separation.zip")))
    d2 = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip")))
    jz = lambda arc, n: json.loads(gzip.decompress(arc.read(n)) if n.endswith(".gz") else arc.read(n))
    raw = jz(sep, "local-data.json.gz")
    G = arr(raw["binary"])
    parent = arr(raw["parent"])
    B = arr(jz(sep, "morning-fixed-matrix.json.gz")["n"])
    ell = arr([row["coeff"] for row in jz(sep, "morning-affine-tests.json.gz")["rows"]])
    a = arr([jz(d2, "d2-source-only-dual.json")["raw_integer_covector"]])
    loc = jz(sep, "gram-affine-matrix-cert.json")
    K = np.zeros((787, 364), dtype=np.int64)
    for i, (idx, (den, terms)) in enumerate(zip(loc["rem"], loc["rhs"])):
        K[idx, i] = int(den) % P
        for j, coef in terms:
            K[loc["cols"][j], i] = (-int(coef)) % P
    sec = jz(d2, "d2-section-columns.json")
    offsets = arr(sec["local_scalar_lifts"], fmod)
    Cstored = arr(sec["primitive_constraint_columns"], fmod)
    words = arr(jz(d2, "d2-spin-rows.json.gz")["ordinary"])
    lifts = jz(d2, "d2-unit-lifts.json.gz")
    nums = arr(lifts["nums"])
    den = int(lifts["den"])
    print("loaded: words %s, lift numerators %s, K %s, parent %s  (%.1f s)"
          % (words.shape, nums.shape, K.shape, parent.shape, time.time() - t0))
    scale = (-pow((8 * den) % P, P - 2, P)) % P
    traces = (mm(words, nums) * scale) % P
    coord = solve(mm(parent, K), (traces - mm(parent, offsets)) % P)
    upper = (offsets + mm(K, coord)) % P
    assert np.array_equal(mm(parent, upper), traces)
    DV = mm(G, upper)                       # 262 x 11 lift columns on the tests
    C2 = mm(ell, DV)
    print("C' == stored C modulo p:", bool(np.array_equal(C2, Cstored)))
    print("a.G.upper zeros modulo p: %d of 11" % int(np.sum(mm(a, DV) == 0)))
    rB = rank(B)
    rBV = rank(np.concatenate([B, DV], axis=1))
    print("rank B = %d, rank [B | lifts] = %d, so 262 - rank = %d" % (rB, rBV, 262 - rBV))
    print("rank of the 42 x 11 matrix C' modulo p:", rank(C2))
    print("prime %d, seconds %.1f" % (P, time.time() - t0))

if __name__ == "__main__":
    main(sys.argv[1])
