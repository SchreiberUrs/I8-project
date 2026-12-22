#!/usr/bin/env python3
"""The detector of the released fixture, reduced modulo the prime of the package (needs python-flint; not part of the package).

Strategy agent B.   python3 -I -B make_detector.py <certificates.zip> <d9-mixed-result.json> <out.npz> [prime]
(version 1.1: the prime is an argument; default 67108859, the prime of version 1.0; name the output detector_<prime>.npz)

Rebuilds exactly over Q, as scripts/fixture_exact_flint.py did for RESPONSE-001 (following the release's
certificates/order3-H6/anatomy.py):  M = [B | G.upper]  (262 x 430), the values of D(J) on the 262 tests, and P = G.c.
Checks: rank_Q(M) = 230; the released row kills M; P equals the release's physical_rows.  Then reduces M and P modulo p.
"""
import gzip, io, json, sys, time, zipfile, hashlib
import numpy as np
from flint import fmpq_mat as Q, fmpz_mat as Z, fmpq
P_MOD = 67108859

def main(path, mixed, out):
    t0 = time.time(); z = zipfile.ZipFile(path)
    sep = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-centered-separation/order3-centered-separation.zip")))
    d2 = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip")))
    jz = lambda arc, n: json.loads(gzip.decompress(arc.read(n)) if n.endswith(".gz") else arc.read(n))
    raw = jz(sep, "local-data.json.gz"); G = Z(raw["binary"]); parent = Z(raw["parent"])
    q = lambda s: fmpq(*[int(t) for t in (str(s).split("/") + ["1"])[:2]])
    c = Q([[q(v)] for v in raw["particular"]])
    B = Z([[int(x) for x in r] for r in jz(sep, "morning-fixed-matrix.json.gz")["n"]])
    a = Z([[int(x) for x in jz(d2, "d2-source-only-dual.json")["raw_integer_covector"]]])
    loc = jz(sep, "gram-affine-matrix-cert.json"); K = Z(787, 364)
    for i, (idx, (den, terms)) in enumerate(zip(loc["rem"], loc["rhs"])):
        K[idx, i] = den
        for j, coef in terms: K[loc["cols"][j], i] = -coef
    sec = jz(d2, "d2-section-columns.json"); offsets = Q([[q(v) for v in row] for row in sec["local_scalar_lifts"]])
    words = Z(jz(d2, "d2-spin-rows.json.gz")["ordinary"]); lifts = jz(d2, "d2-unit-lifts.json.gz")
    traces = -Q(words * Z([[int(v) for v in row] for row in lifts["nums"]])) / (8 * int(lifts["den"]))
    coord = Q(parent * K).solve(traces - Q(parent) * offsets, algorithm="dixon"); upper = offsets + Q(K) * coord
    assert Q(parent) * upper == traces
    DV = Q(G) * upper
    M = Q([[fmpq(B[i, j]) for j in range(419)] + [DV[i, j] for j in range(11)] for i in range(262)]); Pv = Q(G) * c
    rk = M.rank(); assert rk == 230, rk
    assert Q(a) * M == Q(1, 430), "the released row must kill D(J)"
    rows = json.load(open(mixed))["physical_rows"]; same = all(Pv[i, 0] == q(rows[i]) for i in range(262))
    red = lambda x: int(x.p) % P_MOD * pow(int(x.q) % P_MOD, P_MOD - 2, P_MOD) % P_MOD
    assert all(int(M[i, j].q) % P_MOD for i in range(262) for j in range(430)) and all(int(Pv[i, 0].q) % P_MOD for i in range(262))
    Mp = np.array([[red(M[i, j]) for j in range(430)] for i in range(262)], dtype=np.int64); Pp = np.array([red(Pv[i, 0]) for i in range(262)], dtype=np.int64)
    ap = np.array([int(a[0, i]) % P_MOD for i in range(262)], dtype=np.int64)
    np.savez_compressed(out, M=Mp, P=Pp, released_row=ap, prime=P_MOD)
    print("rank over Q of D(J) on the 262 tests: %d; detector dimension %d" % (rk, 262 - rk))
    print("P = G.c equals physical_rows of d9-mixed-result.json on all 262 tests: %s" % same)
    print("released row kills D(J): True; its value on P modulo p: %d" % int(ap @ Pp % P_MOD if False else sum(int(x) * int(y) for x, y in zip(ap, Pp)) % P_MOD))
    print("source: %s, SHA256 %s   (%.0f s)" % (os.path.basename(path), hashlib.sha256(open(path, "rb").read()).hexdigest(), time.time() - t0))

if __name__ == "__main__":
    import os
    if len(sys.argv) > 4: P_MOD = int(sys.argv[4]); assert (1 << 25) < P_MOD < (1 << 26) and all(P_MOD % d for d in range(2, 8193))
    main(*sys.argv[1:4])
