#!/usr/bin/env python3
"""How many conditions does a subset of the 262 released tests carry?

Strategy agent B, I8 project, for RESPONSE-001, item 2(c)/3 (needs python-flint).

    python3 -B fixture_subsets.py <path to certificates.zip>

M = [B | lifts] (262 x 430) has rank 230 over Q (fixture_exact_flint.py).  For a
subset S of n tests, the rows supported on S that kill D(J) form a space of
dimension n - rank(M restricted to S).  This script samples random subsets and
computes the rank of the restriction modulo a prime.  A rank of min(n,230)
modulo a prime certifies the same rank over Q for that subset, because the
rational rank is at least the modular rank and at most min(n,230).

It does not examine all subsets, so it does not prove that the rows are in
general position.
"""
import gzip, io, json, random, sys, time, zipfile
from flint import fmpq_mat as Q, fmpz_mat as Z, fmpq, nmod_mat

PRIME = 2305843009213693951   # 2^61 - 1

def build(path):
    z = zipfile.ZipFile(path)
    sep = zipfile.ZipFile(io.BytesIO(z.read(
        "certificates/order3-centered-separation/order3-centered-separation.zip")))
    d2 = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip")))
    jz = lambda arc, n: json.loads(gzip.decompress(arc.read(n)) if n.endswith(".gz") else arc.read(n))
    raw = jz(sep, "local-data.json.gz")
    G = Z(raw["binary"]); parent = Z(raw["parent"])
    B = Z([[int(x) for x in r] for r in jz(sep, "morning-fixed-matrix.json.gz")["n"]])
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
    words = Z(jz(d2, "d2-spin-rows.json.gz")["ordinary"])
    lifts = jz(d2, "d2-unit-lifts.json.gz")
    traces = -Q(words * Z([[int(v) for v in row] for row in lifts["nums"]])) / (8 * int(lifts["den"]))
    coord = Q(parent * K).solve(traces - Q(parent) * offsets, algorithm="dixon")
    upper = offsets + Q(K) * coord
    DV = Q(G) * upper
    rows = []
    for i in range(262):
        r = [int(B[i, j]) % PRIME for j in range(419)]
        for j in range(11):
            x = DV[i, j]
            r.append(int(x.p) % PRIME * pow(int(x.q) % PRIME, -1, PRIME) % PRIME)
        rows.append(r)
    return rows

def main(path):
    t0 = time.time()
    rows = build(path)
    full = nmod_mat(rows, PRIME).rank()
    print("rank of [B | lifts] modulo 2^61-1: %d (rational rank 230)" % full)
    rng = random.Random(20261121)
    for n, trials in ((200, 50), (230, 200), (231, 200), (240, 100)):
        hist = {}
        for _ in range(trials):
            S = rng.sample(range(262), n)
            r = nmod_mat([rows[i] for i in S], PRIME).rank()
            hist[r] = hist.get(r, 0) + 1
        print("subsets of %d tests, %d random samples: rank histogram %s -> conditions carried: %s"
              % (n, trials, dict(sorted(hist.items())), sorted({n - r for r in hist})))
    print("seconds: %.1f" % (time.time() - t0))

if __name__ == "__main__":
    main(sys.argv[1])
