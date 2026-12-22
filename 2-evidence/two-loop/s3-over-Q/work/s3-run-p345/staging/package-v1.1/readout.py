#!/usr/bin/env python3
"""Readout of S3: projection on the 32-dimensional detector, the relative-sign assignments, and the value of b^3.

Strategy agent B, I8 project.  numpy only.

    python3 readout.py OUT/s3_result.json [--json READOUT.json]     the result of `i8theta.py collect s3 OUT` (version 1.0 or 1.1)
    python3 readout.py --synthetic [trials] [--prime p]              tests of this program on synthetic input

Version 1.1.  The prime is taken from the result file; the detector of that prime is detector_<p>.npz.  A result with one
orientation only (run --orientations 1 or 2) is read as A = -X[1]/4 or A = +X[2]/4; this is right only if the sum of the two
orientations lies in D(J), which a result with both orientations shows (line "relation of the two orientations").
--json writes a summary for reconstruct.py.

Data: detector_<p>.npz (from the release's certificates.zip, see README.md): M = D(J) on the 262 tests (262 x 430), and P, modulo p.
The detector is the left kernel N of M (32 rows).  The class equation  A + b^3 P in D(J)  reads  N.A + b^3 N.P = 0:
31 conditions of proportionality, and the value b^3 = -c, where N.A = c N.P.

Input: for each shape s and each orientation o of the charged pair a vector X[s][o] on the 262 tests.
Released row functional (checked for P in stage S0b): row = (second orientation - first orientation) / 8.
Hypotheses: A = sum_s tau_s (X[s][2] + eps X[s][1]) / 8, with tau_s = +-1 (tau of the first shape present = +1: an overall sign
of A changes the sign of c and cannot be seen by the conditions) and eps = -1 (expected) or +1.  2 x 16 = 32 hypotheses.
"""
import sys, os, json, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
P = M = PV = N = RANK = DP = None                 # set by setup(prime)
inv = lambda a: pow(int(a) % P, P - 2, P)
SHAPES = ("166", "256", "346", "355", "445")

def matmul(A, B):                                  # modulo p, safe for p < 2^26: one column at a time, reduced after every product
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    for k in range(A.shape[1]): out = (out + A[:, k:k + 1] * B[k:k + 1, :]) % P
    return out

def left_kernel(M):
    """rows N with N.M = 0 modulo p, by elimination on [M | 1]"""
    n, m = M.shape; W = np.concatenate([M % P, np.eye(n, dtype=np.int64)], axis=1); r = 0
    for c in range(m):
        piv = next((i for i in range(r, n) if W[i, c]), None)
        if piv is None: continue
        W[[r, piv]] = W[[piv, r]]; W[r] = W[r] * inv(W[r, c]) % P
        f = W[:, c].copy(); f[r] = 0; W = (W - f[:, None] * W[r][None, :]) % P; r += 1
    assert not W[r:, :m].any(); return W[r:, m:], r

def setup(prime):
    global P, M, PV, N, RANK, DP
    f = os.path.join(HERE, "detector_%d.npz" % prime)
    assert os.path.exists(f), "no detector for the prime %d: make it with make_detector.py (needs python-flint and the release's certificates.zip)" % prime
    d = np.load(f); P = int(d["prime"]); assert P == prime and P < (1 << 26); M = d["M"].astype(np.int64); PV = d["P"].astype(np.int64)
    N, RANK = left_kernel(M); DP = matmul(N, PV[:, None])[:, 0]
    assert RANK == 230 and N.shape == (32, 262) and not matmul(N, M).any() and DP.any(), "detector: unexpected rank"
    assert not matmul(d["released_row"].astype(np.int64)[None, :] % P, M).any(), "the released row must kill D(J)"

def hypotheses(X, orient=(1, 2)):
    """X: dict shape -> array (2, 262).  Returns a list of (eps, tau, passed, c, conditions satisfied of 32)."""
    present = [s for s in SHAPES if s in X]; out = []; i8 = inv(8); i4 = inv(4); j0 = int(np.nonzero(DP)[0][0]); orient = tuple(orient)
    vec = {(1, 2): lambda s, eps: (X[s][1] + eps * X[s][0]) % P * i8 % P, (1,): lambda s, eps: (-X[s][0]) % P * i4 % P, (2,): lambda s, eps: X[s][1] % P * i4 % P}[orient]
    for eps in ((-1, +1) if orient == (1, 2) else (-1,)):
        part = {s: matmul(N, vec(s, eps)[:, None])[:, 0] for s in present}
        for rest in itertools.product((1, -1), repeat=len(present) - 1):
            tau = (1,) + rest; dA = np.zeros(32, dtype=np.int64)
            for t, s in zip(tau, present): dA = (dA + t * part[s]) % P
            c = int(dA[j0]) * inv(DP[j0]) % P; ok = int(((dA - c * DP) % P == 0).sum())
            out.append((eps, dict(zip(present, tau)), ok == 32, c, ok))
    return out

def relation(X, tau):
    """does the sum of the two orientations, with the signs tau, lie in D(J)?  And each orientation alone as A = -X[1]/4, +X[2]/4."""
    tot = np.zeros(262, dtype=np.int64)
    for s, t in tau.items(): tot = (tot + t * (X[s][0] + X[s][1])) % P
    rel = not matmul(N, tot[:, None]).any(); alone = {}
    for o in ((1,), (2,)):
        h = [x for x in hypotheses({s: X[s] for s in tau}, o) if x[1] == tau][0]; alone[o[0]] = (h[4], h[3])
    return rel, alone

def report(X, complete=True, orient=(1, 2), summary=None):
    orient = tuple(orient); hyp = hypotheses(X, orient); passed = [h for h in hyp if h[2]]
    print("shapes present: %s; orientations %s; hypotheses tested: %d; prime %d" % (", ".join(sorted(X)), list(orient), len(hyp), P))
    if orient != (1, 2): print("ONE ORIENTATION ONLY: read as A = %s. Right only if the sum of the two orientations lies in D(J) (see the readout of a run with both)." % ("-X[1]/4" if orient == (1,) else "+X[2]/4"))
    if not complete: print("PARTIAL INPUT: sums over a part of the placements. The lines below show the mechanics only and decide nothing.")
    for eps, tau, ok, c, n in hyp:
        if ok or n > 1: print("   eps %+d  signs %s : %s, conditions satisfied %d of 32%s" % (eps, " ".join("%s%s" % ("+" if t > 0 else "-", s) for s, t in tau.items()), "PASS" if ok else "fail", n, ("; c = %d, b^3 = -c = %d (mod p)" % (c, (-c) % P)) if ok else ""))
    if not passed: print("no hypothesis satisfies the 31 conditions (each of the %d hypotheses satisfies only the one condition that defines c)." % len(hyp) if all(h[4] == 1 for h in hyp) else "no hypothesis satisfies the 31 conditions.")
    elif len(passed) > 1: print("%d hypotheses pass: the signs are not identified by the conditions (a partial vector lies in D(J) + span(P))." % len(passed))
    else:
        eps, tau, ok, c, n = passed[0]; print("exactly one hypothesis passes%s." % ("" if eps == -1 else "; NOTE: it has eps = +1, not the expected relative sign of the two orientations"))
        if c == 0: print("c = 0: A itself lies in D(J) on these tests.")
    rel = None
    if len(passed) == 1 and orient == (1, 2):
        rel, alone = relation(X, passed[0][1])
        print("relation of the two orientations: the sum X[1] + X[2] (with the passing signs) lies in D(J): %s" % ("YES" if rel else "NO"))
        for o in (1, 2): print("   orientation %d alone, read as A = %s: conditions satisfied %d of 32, c = %d" % (o, "-X[1]/4" if o == 1 else "+X[2]/4", alone[o][0], alone[o][1]))
        print("   a run with one orientation at another prime is %s" % ("justified by this result." if rel else "NOT justified: both orientations are needed."))
    if summary is not None:
        s = {"what": "I8 readout", "prime": P, "orientations": list(orient), "complete": bool(complete), "passing_hypotheses": len(passed), "orientation_relation": rel}
        if len(passed) == 1: s.update(eps=passed[0][0], signs=passed[0][1], c=int(passed[0][3]))
        summary.update(s)
    return hyp

def synthetic(trials=20, seed=1):
    rng = np.random.default_rng(seed); good = bad = 0; i8 = inv(8)
    for t in range(trials):
        c = int(rng.integers(1, P)); z = rng.integers(0, P, size=(430, 1)); A = (c * PV + matmul(M, z)[:, 0]) % P            # A = c P + an element of D(J)
        tau = dict(zip(SHAPES, (1,) + tuple(int(x) for x in rng.choice((1, -1), size=4)))); eps = int(rng.choice((1, -1)))     # planted signs
        X = {s: rng.integers(0, P, size=(2, 262)) for s in SHAPES}; s5 = SHAPES[-1]
        rest = np.zeros(262, dtype=np.int64)
        for s in SHAPES[:-1]: rest = (rest + tau[s] * ((X[s][1] + eps * X[s][0]) % P * i8 % P)) % P
        X[s5][1] = (tau[s5] * 8 * ((A - rest) % P) - eps * X[s5][0]) % P                                                       # so that the planted hypothesis gives A
        hyp = hypotheses(X); passed = [h for h in hyp if h[2]]
        ok = len(passed) == 1 and passed[0][0] == eps and passed[0][1] == tau and passed[0][3] == c
        if ok and eps == -1 and t % 2 == 0:                                                                                 # version 1.1: plant the relation X[1] + X[2] in D(J) and read one orientation
            Z = {s: X[s].copy() for s in SHAPES}; zz = matmul(M, rng.integers(0, P, size=(430, 1)))[:, 0]; acc = np.zeros(262, dtype=np.int64)
            for s in SHAPES[:-1]: acc = (acc + tau[s] * (Z[s][0] + Z[s][1])) % P
            d = (tau[s5] * ((zz - acc) % P) - Z[s5][0] - Z[s5][1]) % P; h2 = inv(2)                                          # change X[s5][1] and X[s5][0] by d/2 each: A is unchanged, the sum becomes zz
            Z[s5][1] = (Z[s5][1] + d * h2) % P; Z[s5][0] = (Z[s5][0] + d * h2) % P
            rel, alone = relation(Z, tau); r0, _ = relation(X, tau); ok = ok and rel and alone[1] == (32, c) and alone[2] == (32, c) and not r0
        good += ok
        Y = {s: rng.integers(0, P, size=(2, 262)) for s in SHAPES}; hy = hypotheses(Y); bad += int(any(h[2] for h in hy) or any(h[4] != 1 for h in hy))
    print("synthetic A = c P + D(J) with planted signs: %d trials, constant c and all planted signs recovered, and no other hypothesis passing: %d" % (trials, good))
    print("random input: %d trials x 32 hypotheses, any pass or any second condition satisfied by chance: %d" % (trials, bad))
    print("chance that a random vector passes for some hypothesis: at most 32 / p^31 = 10^(%.0f)" % (np.log10(32) - 31 * np.log10(P)))
    return good == trials and bad == 0

if __name__ == "__main__":
    a = sys.argv[1:]; val = lambda k: a[a.index(k) + 1] if k in a else None
    if a[:1] == ["--synthetic"]:
        setup(int(val("--prime") or os.environ.get("I8_PRIME") or open(os.path.join(HERE, "PRIME.txt")).read().split()[0]))
        sys.exit(0 if synthetic(int(a[1]) if len(a) > 1 and a[1].isdigit() else 20) else 1)
    elif a:
        r = json.load(open(a[0])); assert r["mode"] == "s3"; setup(int(r["prime"])); summ = {}
        report({s: np.array(v, dtype=np.int64) for s, v in r["per_shape"].items()}, r["complete"], r.get("orientations", [1, 2]), summ)
        if val("--json"):
            summ["package_version"] = r.get("package_version"); json.dump(summ, open(val("--json"), "w"), indent=1); print("summary written to %s" % val("--json"))
    else: print(__doc__)
