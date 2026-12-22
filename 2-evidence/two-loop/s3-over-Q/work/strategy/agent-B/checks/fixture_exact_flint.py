#!/usr/bin/env python3
"""Exact rank of D(J) on the released ten-leg fixture (needs python-flint).

Strategy agent B, I8 project, for RESPONSE-001.  Run where python-flint is
installed (it was run in the agent's cloud workspace on a staged copy of the
public certificates.zip; python-flint 0.9.0, NumPy not needed).

    python3 -B fixture_exact_flint.py <path to certificates.zip>

It rebuilds the eleven lift columns exactly, following the release's
certificates/order3-H6/anatomy.py (upper = offsets + K coord with
(parent K) coord = traces - parent offsets), and then computes over Q:

  * rank of B (262 x 419) and of [B | G upper] (262 x 430);
  * the left kernel of [B | G upper], i.e. all rows that kill D(J);
  * the values of these rows on P = G c;
  * that the released row a lies in this kernel and has the released value on P.

Everything here is exact rational arithmetic (flint fmpq_mat).
"""
import gzip, io, json, sys, time, zipfile
from flint import fmpq_mat as Q, fmpz_mat as Z, fmpq

def main(path):
    t0 = time.time()
    z = zipfile.ZipFile(path)
    sep = zipfile.ZipFile(io.BytesIO(z.read(
        "certificates/order3-centered-separation/order3-centered-separation.zip")))
    d2 = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip")))
    jz = lambda arc, n: json.loads(gzip.decompress(arc.read(n)) if n.endswith(".gz") else arc.read(n))
    raw = jz(sep, "local-data.json.gz")
    G = Z(raw["binary"])
    parent = Z(raw["parent"])
    c = Q([[fmpq(*map(int, (str(q).split("/") + ["1"])[:2]))] for q in raw["particular"]])
    B = Z([[int(x) for x in r] for r in jz(sep, "morning-fixed-matrix.json.gz")["n"]])
    dual = jz(d2, "d2-source-only-dual.json")
    a = Z([[int(x) for x in dual["raw_integer_covector"]]])
    loc = jz(sep, "gram-affine-matrix-cert.json")
    K = Z(787, 364)
    for i, (idx, (den, terms)) in enumerate(zip(loc["rem"], loc["rhs"])):
        K[idx, i] = den
        for j, coef in terms:
            K[loc["cols"][j], i] = -coef
    sec = jz(d2, "d2-section-columns.json")
    def q(s):
        s = str(s).split("/")
        return fmpq(int(s[0]), int(s[1]) if len(s) > 1 else 1)
    offsets = Q([[q(v) for v in row] for row in sec["local_scalar_lifts"]])
    Cst = Q([[q(v) for v in row] for row in sec["primitive_constraint_columns"]])
    words = Z(jz(d2, "d2-spin-rows.json.gz")["ordinary"])
    lifts = jz(d2, "d2-unit-lifts.json.gz")
    traces = -Q(words * Z([[int(v) for v in row] for row in lifts["nums"]])) / (8 * int(lifts["den"]))
    print("loaded (%.1f s)" % (time.time() - t0), flush=True)
    coord = Q(parent * K).solve(traces - Q(parent) * offsets, algorithm="dixon")
    upper = offsets + Q(K) * coord
    assert Q(parent) * upper == traces
    print("exact lifts built (%.1f s)" % (time.time() - t0), flush=True)
    DV = Q(G) * upper                                   # 262 x 11
    assert Q(a) * DV == Q(1, 11), "released row does not kill the lifts"
    ell = Z([[int(x) for x in row["coeff"]] for row in jz(sep, "morning-affine-tests.json.gz")["rows"]])
    print("stored C equals ell.G.upper exactly:", Q(ell) * DV == Cst)
    assert ell * B == Z(42, 419)
    rB = Q(B).rank()
    M = Q([[fmpq(B[i, j]) for j in range(419)] + [DV[i, j] for j in range(11)] for i in range(262)])
    rM = M.rank()
    print("rank_Q(B) = %d, rank_Q[B | lifts] = %d, left kernel of D(J): %d" % (rB, rM, 262 - rM))
    # left kernel = kernel of M^T
    num, _ = M.transpose().numer_denom()
    ker, nullity = num.nullspace()
    N = Q([[fmpq(ker[i, k]) for i in range(262)] for k in range(nullity)])   # nullity x 262
    assert N * M == Q(nullity, 430)
    P = Q(G) * c                                        # 262 x 1
    vals = N * P
    nz = sum(1 for k in range(nullity) if vals[k, 0] != 0)
    print("kernel rows: %d, nonzero on P: %d" % (nullity, nz))
    aP = (Q(a) * P)[0, 0]
    print("a(P) equals the released value:", str(aP) == str(dual["value"]), "; a(P) mod 1009 =", int(aP.p) % 1009)
    # a in the kernel span: rank of N with a appended stays the same
    Na = Q([[N[k, i] for i in range(262)] for k in range(nullity)] + [[fmpq(a[0, i]) for i in range(262)]])
    print("a lies in the kernel span:", Na.rank() == nullity)
    # the hyperplane of rows vanishing on P has dimension nullity-1 when P is nonzero in the cokernel
    print("image of P in the cokernel is nonzero:", nz > 0, "; rows vanishing on P: dimension", nullity - (1 if nz else 0))
    print("seconds: %.1f" % (time.time() - t0))

if __name__ == "__main__":
    main(sys.argv[1])
