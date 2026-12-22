#!/usr/bin/env python3
"""consume.py -- independent CRT / projection consumer for the S3 orientation-2 raw rows (I8 project).

Standby agent G1 (Opus), 26 Nov 2026, written from the specification (work/char0/outbox/REPORT-char0.md sections 1-4,
twisted/shared/PREREGISTRATION-S3-ADDENDUM-05.md, the package-v1.1 formats). char0's code was not opened.

Usage
    python3 -I -B consume.py [options] RESULT.json [RESULT.json ...]
    python3 -I -B consume.py --selftest [--seed S]

    RESULT.json      a collection written by `i8theta.py collect s3 OUT` (package 1.0 or 1.1): keys prime, mode, complete,
                     per_shape = {shape: [2][262] residues}, index 0 = orientation 1, index 1 = orientation 2;
                     package 1.1 adds "orientations".
    --frozen P=FILE  the frozen readout's result for prime P: readout.py --json summary (needs "c") or readout.py's text
                     output (the registered line "eps -1  signs +166 +256 +346 +355 +445 : PASS ... c = N"). Required for
                     every prime unless --no-frozen is given.
    --expect-c P=R   expected residue at prime P instead of a frozen readout (used by the self-tests).
    --bound B        bound on |D_X (X_2)_r| (default: REPORT-char0 section 2, orientation 2).
    --dx D           denominator D_X (default 15559084148402995200000).
    --json OUT       write the result summary.

What it does
  1. Builds the integer detector N (32 x 262) from the rational detector: n_k = primitive(u_k . ell), u_k from
     fixture-detector.json, ell = rows[].coeff of morning-affine-tests.json.gz; checks it against the frozen package
     detectors (rank 32 mod p, N.M_p = 0 mod p, P mod p = the package column) and against the stored exact values on P.
  2. Per prime: validates the collection, forms the registered read A_2 = sum_s X_s[2] / 4 (all five shape signs +,
     orientation 2), computes c mod p from N.A_2 = c N.P at the first nonzero coordinate of N.P, tests the other 31
     conditions, and compares c with the frozen readout. With both orientations present it also tests N(X_1 + X_2) = 0.
  3. Across primes: if the product M of the distinct primes is > 2*bound, lifts D_X*(X_2)_r by CRT to the centred
     representative (the unique integer of absolute value <= bound), divides by D_X, applies N exactly over Q, and
     reports c and the 31 conditions. Otherwise says "modulus insufficient" and stops after the modular checks; with at
     least two primes it then also reports the bounded rational reconstruction of the scalar c (Addendum 05).
Exit status 0 = every check passed; 1 = a check failed (the message says which); 2 = usage error.
Arithmetic: Python integers and fractions only (numpy is used only to load the package's .npz detectors).
"""
import sys, os, json, gzip, hashlib, random, copy
from fractions import Fraction
from math import gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.dirname(HERE)
SHAPES = ("166", "256", "346", "355", "445")
D_X = 15559084148402995200000
BOUND_O2 = 53249157199923447662626928276275200000
DEF = {
    "P": os.path.join(WORK, "audit-twisted", "replay", "d9", "d9-mixed-result.json"),
    "fixture": os.path.join(WORK, "strategy", "agent-B", "checks", "fixture-detector.json"),
    "ell": os.path.join(os.path.dirname(WORK), "archive", "Codex", "I8-allorder", "night-rank4", "morning-affine-tests.json.gz"),
    "npz": os.path.join(WORK, "strategy", "agent-B", "stages", "package-v1.1"),
}
SHA = {"P": "43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc",
       "fixture": "08c9a80b0b864101cebc58f94f2969049c8a23cb437fff636a479bf8255a1801",
       "ell": "1df2491f218c6d0d03001a396a7a3fd64bc87dabf61d20bdae675cddcea75260"}
PACKAGE_PRIMES = (67108859, 67108837, 67108819)


class Fail(Exception):
    """a check failed: printed loudly, exit status 1"""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def is_prime(n):
    """deterministic Miller-Rabin, valid for n < 3.3e24"""
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True


# ------------------------------------------------------------------ static inputs: P and the rational detector N
def load_static(paths, log, check_sha=True):
    for k in ("P", "fixture", "ell"):
        h = sha256(paths[k])
        log("input %-8s %s  sha256 %s%s" % (k, os.path.relpath(paths[k], WORK), h, "" if h == SHA[k] else "  (differs from the REPORT-char0 table)"))
        if check_sha and h != SHA[k]: raise Fail("input %s does not have the registered SHA-256" % k)
    P = [Fraction(x) for x in json.load(open(paths["P"]))["physical_rows"]]
    if len(P) != 262: raise Fail("P must have 262 entries")
    lcm = 1
    for x in P: lcm = lcm * x.denominator // gcd(lcm, x.denominator)
    fx = json.load(open(paths["fixture"])); ell = [[int(c) for c in r["coeff"]] for r in json.load(gzip.open(paths["ell"]))["rows"]]
    if len(ell) != 42 or any(len(r) != 262 for r in ell): raise Fail("ell must be 42 x 262")
    U = [[int(x) for x in row] for row in fx["u_basis_primitive"]]
    if len(U) != 32 or any(len(r) != 42 for r in U): raise Fail("u_basis_primitive must be 32 x 42")
    N = []; Gs = []
    for u in U:
        n = [sum(u[i] * ell[i][r] for i in range(42)) for r in range(262)]
        g = 0
        for x in n: g = gcd(g, x)
        if g == 0: raise Fail("a detector row is zero")
        N.append([x // g for x in n]); Gs.append(g)
    # the stored exact (pivot-normalised) basis and its values on P: u_exact = lam * u_prim, value = lam * g * (n . P)
    nP = [sum(n[r] * P[r] for r in range(262)) for n in N]
    for k, (ue, up) in enumerate(zip(fx["u_basis_exact"], U)):
        ue = [Fraction(x) for x in ue]; i0 = next(i for i in range(42) if up[i]); lam = ue[i0] / up[i0]
        if any(ue[i] != lam * up[i] for i in range(42)): raise Fail("u_basis_exact[%d] is not proportional to u_basis_primitive[%d]" % (k, k))
        if Fraction(fx["values_on_P"][k]) != lam * Gs[k] * nP[k]: raise Fail("stored exact value on P differs for detector row %d" % k)
    if any(v == 0 for v in nP): raise Fail("N.P has a zero entry")
    log("P: 262 rationals, denominator LCM %d, max |P_r| = %s; N: 32 x 262 integers, max row L1 norm %d bits; N.P: 32 nonzero values; "
        "stored exact values on P reproduced for all 32 rows" % (lcm, max(P, key=abs).__abs__(), max(sum(abs(x) for x in n) for n in N).bit_length()))
    return P, N, nP


def rank_mod(rows, p):
    A = [[x % p for x in r] for r in rows]; rk = 0; ncol = len(A[0])
    for c in range(ncol):
        piv = next((i for i in range(rk, len(A)) if A[i][c]), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]; iv = pow(A[rk][c], -1, p); A[rk] = [x * iv % p for x in A[rk]]
        for i in range(len(A)):
            if i != rk and A[i][c]:
                f = A[i][c]; A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rk])]
        rk += 1
        if rk == len(A): break
    return rk


def check_package_detectors(N, P, npz_dir, log):
    import numpy as np
    for p in PACKAGE_PRIMES:
        f = os.path.join(npz_dir, "detector_%d.npz" % p)
        if not os.path.exists(f): log("package detector for %d: absent (not checked)" % p); continue
        d = np.load(f); assert int(d["prime"]) == p
        Mp = d["M"].astype(np.int64) % p; Pp = [int(x) % p for x in d["P"]]
        Np = np.array([[x % p for x in n] for n in N], dtype=np.int64)
        prodm = np.zeros((32, Mp.shape[1]), dtype=np.int64)
        for k in range(262): prodm = (prodm + Np[:, k:k + 1] * Mp[k:k + 1, :]) % p
        mine = [(x.numerator * pow(x.denominator, -1, p)) % p for x in P]
        r = rank_mod(N, p)
        ok = (r == 32) and not prodm.any() and mine == Pp
        log("package detector %d: rank N mod p = %d, N.M_p = 0: %s, P mod p = package column: %s" % (p, r, not prodm.any(), mine == Pp))
        if not ok: raise Fail("the rational detector does not match the package detector at %d" % p)


# ------------------------------------------------------------------ collections
def validate(res, label, orientation=2):
    """returns (p, X2, X1 or None, info); raises Fail on anything inconsistent"""
    for k in ("prime", "mode", "complete", "per_shape"):
        if k not in res: raise Fail("%s: key %r missing" % (label, k))
    if res["mode"] != "s3": raise Fail("%s: mode is %r, not 's3'" % (label, res["mode"]))
    if res["complete"] is not True: raise Fail("%s: collection not complete" % label)
    p = res["prime"]
    if not isinstance(p, int) or isinstance(p, bool): raise Fail("%s: prime is not an integer" % label)
    if not (60000000 < p < (1 << 26)): raise Fail("%s: prime %d outside the package range (6e7, 2^26)" % (label, p))
    if not is_prime(p): raise Fail("%s: %d is not prime" % (label, p))
    ps = res["per_shape"]
    if sorted(ps) != sorted(SHAPES): raise Fail("%s: shapes %s, expected exactly %s" % (label, sorted(ps), list(SHAPES)))
    orients = res.get("orientations", [1, 2])
    if orientation not in orients: raise Fail("%s: orientation %d not in the collection (orientations %s)" % (label, orientation, orients))
    if any(o not in (1, 2) for o in orients): raise Fail("%s: unknown orientations %s" % (label, orients))
    for s in SHAPES:
        a = ps[s]
        if not (isinstance(a, list) and len(a) == 2 and all(isinstance(v, list) and len(v) == 262 for v in a)):
            raise Fail("%s: per_shape[%s] is not [2][262]" % (label, s))
        for o in (0, 1):
            if any((not isinstance(x, int)) or isinstance(x, bool) or not (0 <= x < p) for x in a[o]):
                raise Fail("%s: per_shape[%s][%d] has an entry that is not a residue modulo %d" % (label, s, o, p))
        for o in (1, 2):
            if o not in orients and any(a[o - 1]):
                raise Fail("%s: orientation %d is not declared but per_shape[%s][%d] is nonzero" % (label, o, s, o - 1))
    X2 = [sum(ps[s][1][r] for s in SHAPES) % p for r in range(262)]
    X1 = [sum(ps[s][0][r] for s in SHAPES) % p for r in range(262)] if 1 in orients else None
    return p, X2, X1, {"package_version": res.get("package_version"), "orientations": orients}


def modular_read(p, vec, N, P):
    """c and the failing rows for N.vec = c N.P mod p, c fixed at the first nonzero coordinate of N.P (Addendum 05)"""
    Pp = [(x.numerator * pow(x.denominator, -1, p)) % p for x in P]
    dP = [sum(n[r] % p * Pp[r] for r in range(262)) % p for n in N]
    dA = [sum(n[r] % p * vec[r] for r in range(262)) % p for n in N]
    j0 = next((i for i in range(32) if dP[i]), None)
    if j0 is None: raise Fail("N.P vanishes modulo %d (bad prime)" % p)
    c = dA[j0] * pow(dP[j0], -1, p) % p
    fails = [i for i in range(32) if (dA[i] - c * dP[i]) % p]
    return c, fails, j0, dA


def frozen_c(path, p):
    if path.endswith(".json"):
        d = json.load(open(path))
        if d.get("prime") != p: raise Fail("frozen readout %s is for prime %s, not %d" % (path, d.get("prime"), p))
        if "c" not in d: raise Fail("frozen readout %s has no single passing hypothesis (no 'c'); give the text output instead" % path)
        if any(v != 1 for v in d.get("signs", {}).values()) or d.get("eps", -1) != -1: raise Fail("frozen readout %s: the passing hypothesis is not the registered one" % path)
        return int(d["c"])
    txt = open(path).read()
    if ("prime %d" % p) not in txt: raise Fail("frozen readout text %s does not name the prime %d" % (path, p))
    for line in txt.splitlines():
        if "eps -1  signs +166 +256 +346 +355 +445 : PASS" in line and "conditions satisfied 32 of 32" in line:
            return int(line.split("; c = ")[1].split(",")[0])
    raise Fail("frozen readout text %s: the registered hypothesis does not pass" % path)


def crt_pair(a, m, b, n):
    """x = a mod m, x = b mod n (coprime) -> x mod mn"""
    t = (b - a) * pow(m, -1, n) % n
    return a + m * t, m * n


def ratrecon(x, M, B):
    """the reduced n/d with |n| <= B, 1 <= d <= B, n = d x mod M, or None (B with 2B^2 < M makes it unique)"""
    r0, r1, s0, s1 = M, x % M, 0, 1
    while r1 > B:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > B: return None
    n, d = (r1, s1) if s1 > 0 else (-r1, -s1)
    if gcd(n, d) != 1 or gcd(d, M) != 1: return None
    return Fraction(n, d)


# ------------------------------------------------------------------ the consumer
def consume(cols, P, N, nP, bound=BOUND_O2, dx=D_X, frozen=None, expect=None, require_frozen=True, log=print, modular_gate=True):
    """cols: list of (label, result-dict). Returns a summary dict; raises Fail on any failed check.
    modular_gate=False (self-tests only) logs failed modular conditions instead of stopping, so that the exact path is exercised."""
    frozen = frozen or {}; expect = expect or {}
    if bound <= 0 or dx <= 0: raise Fail("bound and D_X must be positive")
    per = {}; summary = {"primes": [], "modular": {}, "bound": str(bound), "D_X": str(dx)}
    for label, res in cols:
        p, X2, X1, info = validate(res, label)
        if p in per:
            if per[p]["X2"] != X2: raise Fail("prime %d supplied twice with different orientation-2 residues (%s)" % (p, label))
            log("prime %d supplied again (%s): identical orientation-2 residues, used once" % (p, label)); continue
        if dx % p == 0 or 4 % p == 0: raise Fail("prime %d divides 4 D_X" % p)
        A2 = [x * pow(4, -1, p) % p for x in X2]
        c, fails, j0, _ = modular_read(p, A2, N, P)
        line = "prime %d (%s, package %s, orientations %s): registered read A_2 = sum_s X_s[2]/4: c = %d (mod p) at detector row %d; conditions failing: %d of 31%s" % (
            p, label, info["package_version"], info["orientations"], c, j0, len(fails), "" if not fails else " (first: row %d)" % fails[0])
        log(line)
        rec = {"c": c, "failing_conditions": len(fails), "label": label}
        if X1 is not None:
            even = [(a + b) % p for a, b in zip(X1, X2)]
            _, _, _, dE = modular_read(p, even, N, P)
            rawzero = not any(even)
            A = [(b - a) * pow(8, -1, p) % p for a, b in zip(X1, X2)]
            c12, f12, _, _ = modular_read(p, A, N, P)
            log("   both orientations present: N(X_1 + X_2) = 0 mod p: %s (raw even sum zero on all rows: %s); two-orientation read (X_2 - X_1)/8: c = %d, failing %d"
                % (not any(dE), rawzero, c12, len(f12)))
            rec.update(even_sum_in_kernel=not any(dE), c_two_orientation=c12)
        if fails and modular_gate: raise Fail("prime %d: %d of the 31 conditions fail for the registered read (first failing detector row %d)" % (p, len(fails), fails[0]))
        if p in frozen:
            fc = frozen_c(frozen[p], p); rec["frozen_c"] = fc
            log("   frozen readout (%s): c = %d -> %s" % (os.path.basename(frozen[p]), fc, "AGREES" if fc == c else "DISAGREES"))
            if fc != c: raise Fail("prime %d: c = %d differs from the frozen readout's c = %d" % (p, c, fc))
        elif p in expect:
            rec["expected_c"] = expect[p]; log("   expected residue %d -> %s" % (expect[p], "AGREES" if expect[p] == c else "DISAGREES"))
            if expect[p] != c: raise Fail("prime %d: c = %d differs from the expected residue %d" % (p, c, expect[p]))
        elif require_frozen: raise Fail("prime %d: no frozen readout supplied (use --frozen %d=FILE, or --no-frozen)" % (p, p))
        else: log("   no frozen readout supplied for this prime (not compared)")
        per[p] = {"X2": X2, "c": c}; summary["modular"][str(p)] = rec
    primes = sorted(per); summary["primes"] = primes
    M = 1
    for p in primes: M *= p
    summary["modulus_bits"] = M.bit_length(); summary["twice_bound_bits"] = (2 * bound).bit_length()
    if M <= 2 * bound:
        log("modulus insufficient: product of %d distinct primes = %d (%d bits) <= 2*bound (%d bits). Stopped after the modular checks."
            % (len(primes), M, M.bit_length(), (2 * bound).bit_length()))
        summary["verdict"] = "modulus insufficient"
        if len(primes) >= 2:
            x, m = per[primes[0]]["c"], primes[0]
            for p in primes[1:]: x, m = crt_pair(x, m, per[p]["c"], p)
            B = isqrt((m - 1) // 2); cand = ratrecon(x, m, B)
            log("scalar c: CRT x = %d mod %d; bounded reconstruction with |n|, d <= %d (2B^2 < M): %s"
                % (x, m, B, "unique candidate %s" % cand if cand is not None else "no candidate"))
            summary["scalar_crt"] = {"x": str(x), "M": str(m), "B": B, "candidate": str(cand) if cand is not None else None}
        return summary
    # signed-integer lift of D_X * X_2
    Y = []
    for r in range(262):
        y, m = (dx * per[primes[0]]["X2"][r]) % primes[0], primes[0]
        for p in primes[1:]: y, m = crt_pair(y, m, (dx * per[p]["X2"][r]) % p, p)
        y %= M
        if y > M // 2: y -= M
        if abs(y) > bound: raise Fail("row %d: the centred lift %d exceeds the declared bound %d: inputs inconsistent with the bound" % (r, y, bound))
        Y.append(y)
    log("lift: product of %d distinct primes = %d bits > 2*bound = %d bits; 262 centred integers D_X (X_2)_r, max |.| = %d (%d bits)"
        % (len(primes), M.bit_length(), (2 * bound).bit_length(), max(abs(y) for y in Y), max(abs(y) for y in Y).bit_length()))
    # exact projection over Q:  A_2 = Y / (4 D_X);  a_i = n_i . Y (integer);  N.A_2 = a / (4 D_X);  (N.P)_i = nP_i
    a = [sum(n[r] * Y[r] for r in range(262)) for n in N]
    j = 0
    c = Fraction(a[j], 4 * dx) / nP[j]
    fails = [i for i in range(32) if Fraction(a[i], 4 * dx) != c * nP[i]]
    cj = {Fraction(a[i], 4 * dx) / nP[i] for i in range(32)}
    for p in primes:
        if (c.numerator - per[p]["c"] * c.denominator) % p: raise Fail("exact c = %s does not reduce to the modular c at %d" % (c, p))
    log("exact projection over Q: c = %s (pivot: detector row %d); conditions failing: %d of 31; distinct values of (N.A_2)_i/(N.P)_i over the 32 rows: %d; "
        "c reduces to the modular c at every prime" % (c, j, len(fails), len(cj)))
    summary.update(verdict="lifted", c=str(c), failing_conditions=len(fails), Y=[str(y) for y in Y])
    if fails: raise Fail("exact projection: %d of the 31 conditions fail (first failing detector row %d)" % (len(fails), fails[0]))
    return summary


# ------------------------------------------------------------------ self-tests
def random_primes(k, rng, avoid=()):
    out = set()
    while len(out) < k:
        q = rng.randrange(60000001, 1 << 26) | 1
        if is_prime(q) and q not in avoid and D_X % q: out.add(q)
    return sorted(out)


def collection_from_Y(Y, p, rng, dx=D_X, orientations=(2,)):
    """per-shape residues at p whose orientation-2 sum is X_2 = Y / D_X, split at random over the five shapes"""
    X2 = [(y % p) * pow(dx, -1, p) % p for y in Y]
    parts = {s: [rng.randrange(p) for _ in range(262)] for s in SHAPES[:-1]}
    last = [(X2[r] - sum(parts[s][r] for s in SHAPES[:-1])) % p for r in range(262)]
    parts[SHAPES[-1]] = last
    ps = {s: [[0] * 262 if 1 not in orientations else [rng.randrange(p) for _ in range(262)], parts[s]] for s in SHAPES}
    return {"prime": p, "mode": "s3", "package_version": "synthetic", "complete": True, "orientations": list(orientations), "per_shape": ps}


def selftest(seed, log, P, N, nP, paths):
    rng = random.Random(seed); results = []
    quiet = lambda *a, **k: None

    def expect_fail(name, fn, must=None):
        try: fn()
        except Fail as e:
            ok = must is None or must in str(e)
            log("  [%s] failed loudly %s: %s" % (name, "as required" if ok else "BUT NOT AT THE REQUIRED STEP (%r)" % must, e)); results.append((name, ok)); return
        log("  [%s] DID NOT FAIL -- self-test error" % name); results.append((name, False))

    def expect_ok(name, fn, check):
        try: s = fn()
        except Fail as e:
            log("  [%s] unexpected failure: %s" % (name, e)); results.append((name, False)); return None
        ok = check(s); log("  [%s] %s" % (name, "ok" if ok else "WRONG RESULT")); results.append((name, ok)); return s

    log("== T1: the first prime from work/s3-run/results/s3_result.json")
    p1path = os.path.join(WORK, "s3-run", "results", "s3_result.json"); p1txt = os.path.join(WORK, "s3-run", "results", "readout.txt")
    log("  s3_result.json sha256 %s; readout.txt sha256 %s" % (sha256(p1path), sha256(p1txt)))
    r1 = json.load(open(p1path))
    s = expect_ok("p1 registered read", lambda: consume([("p1", r1)], P, N, nP, frozen={67108859: p1txt}, log=lambda m: log("    " + m)),
                  lambda s: s["modular"]["67108859"]["c"] == 40501245 and s["modular"]["67108859"]["failing_conditions"] == 0 and s["verdict"] == "modulus insufficient")

    log("== T2: synthetic rational vectors with known denominators inside the bound, reduced at 5-7 random primes")
    Pint = [x * 10 for x in P]                                   # integers
    def Y_of_c(c):                                               # D_X * X_2 for A_2 = c P, i.e. X_2 = 4 c P
        Y = [4 * D_X * c * x for x in P]
        assert all(y.denominator == 1 for y in Y), "planted c does not give integral D_X X_2"
        return [int(y) for y in Y]
    for k, c in ((5, Fraction(9, 512)), (6, Fraction(-1, 3)), (7, Fraction(72)), (5, Fraction(0)), (5, Fraction(-7, 2048))):
        Y = Y_of_c(c); assert max(abs(y) for y in Y) <= BOUND_O2
        pr = random_primes(k, rng); cols = [("syn%d" % q, collection_from_Y(Y, q, rng)) for q in pr]
        exp = {q: (c.numerator * pow(c.denominator, -1, q)) % q for q in pr}
        expect_ok("planted c = %s at %d primes %s" % (c, k, pr), lambda: consume(cols, P, N, nP, expect=exp, log=quiet),
                  lambda s, Y=Y, c=c: s["verdict"] == "lifted" and s["c"] == str(c) and s["failing_conditions"] == 0 and [int(y) for y in s["Y"]] == Y)
    # non-proportional rational vectors: exact recovery of the integers, and loud failure of the conditions
    for t in range(3):
        Y = [rng.randrange(-BOUND_O2, BOUND_O2 + 1) for _ in range(262)]; pr = random_primes(5, rng)
        cols = [("rnd%d" % q, collection_from_Y(Y, q, rng)) for q in pr]
        def run(cols=cols): return consume(cols, P, N, nP, require_frozen=False, log=quiet)
        expect_fail("random rational vector %d (proportionality must fail at the first prime)" % t, run)
        # the lift itself, bypassing the modular gate: recover Y exactly
        M = 1
        for q in pr: M *= q
        rec = []
        for r in range(262):
            y, m = (Y[r] % pr[0]), pr[0]
            for q in pr[1:]: y, m = crt_pair(y, m, Y[r] % q, q)
            y %= M; rec.append(y - M if y > M // 2 else y)
        ok = rec == Y; log("  [random vector %d: CRT lift of D_X X_2 recovers all 262 integers exactly] %s" % (t, "ok" if ok else "WRONG")); results.append(("lift %d" % t, ok))
    # proportional plus a perturbation of one row by one unit of 1/D_X: lift exact, modular conditions fail
    Y = Y_of_c(Fraction(9, 512)); Y[17] += 1; pr = random_primes(5, rng)
    cols = [("pert%d" % q, collection_from_Y(Y, q, rng)) for q in pr]
    expect_fail("9/512 P plus 1/D_X at row 17", lambda: consume(cols, P, N, nP, require_frozen=False, log=quiet))
    # the same with the modular gate switched off: the exact projection over Q must find the failure itself
    expect_fail("9/512 P plus 1/D_X at row 17, modular gate off (exact path)",
                lambda: consume(cols, P, N, nP, require_frozen=False, log=quiet, modular_gate=False), must="exact projection")
    Yr = [rng.randrange(-BOUND_O2, BOUND_O2 + 1) for _ in range(262)]; prr = random_primes(5, rng)
    colr = [("rg%d" % q, collection_from_Y(Yr, q, rng)) for q in prr]
    expect_fail("random rational vector, modular gate off (exact path)", lambda: consume(colr, P, N, nP, require_frozen=False, log=quiet, modular_gate=False),
                must="exact projection")
    Y9 = Y_of_c(Fraction(9, 512)); col9 = [("g%d" % q, collection_from_Y(Y9, q, rng)) for q in prr]
    expect_ok("9/512 P, modular gate off: exact path gives 9/512 and 31 conditions", lambda: consume(col9, P, N, nP, require_frozen=False, log=quiet, modular_gate=False),
              lambda s: s["verdict"] == "lifted" and s["c"] == "9/512" and s["failing_conditions"] == 0)

    log("== T3: corrupted inputs")
    def mutate(f):
        r = copy.deepcopy(r1); f(r); return r
    expect_fail("flipped residue (p1, shape 346, orientation 2, row 100)",
                lambda: consume([("p1-flip", mutate(lambda r: r["per_shape"]["346"][1].__setitem__(100, (r["per_shape"]["346"][1][100] + 1) % 67108859)))],
                                P, N, nP, frozen={67108859: p1txt}, log=quiet))
    expect_fail("p1 residues labelled with the prime 67108837 (expected 9/512 there)",
                lambda: consume([("p1-as-p2", mutate(lambda r: r.__setitem__("prime", 67108837)))], P, N, nP, expect={67108837: 22413303}, log=quiet))
    expect_fail("composite 'prime' 67108863", lambda: consume([("comp", mutate(lambda r: r.__setitem__("prime", 67108863)))], P, N, nP, require_frozen=False, log=quiet))
    expect_fail("prime outside the package range (2^26 + 15)", lambda: consume([("big", mutate(lambda r: r.__setitem__("prime", (1 << 26) + 15)))], P, N, nP, require_frozen=False, log=quiet))
    expect_fail("missing shape 445", lambda: consume([("miss", mutate(lambda r: r["per_shape"].pop("445")))], P, N, nP, frozen={67108859: p1txt}, log=quiet))
    expect_fail("collection marked incomplete", lambda: consume([("inc", mutate(lambda r: r.__setitem__("complete", False)))], P, N, nP, frozen={67108859: p1txt}, log=quiet))
    expect_fail("declared orientations [1] only", lambda: consume([("o1", mutate(lambda r: r.__setitem__("orientations", [1])))], P, N, nP, frozen={67108859: p1txt}, log=quiet))
    def swap(r):
        for s in SHAPES: r["per_shape"][s] = [r["per_shape"][s][1], r["per_shape"][s][0]]
    expect_fail("orientations swapped (orientation-1 data in the orientation-2 slot)", lambda: consume([("swap", mutate(swap))], P, N, nP, frozen={67108859: p1txt}, log=quiet))
    def o2_with_junk(r):
        r["orientations"] = [2]; r["per_shape"]["166"][0][5] = 1
    expect_fail("orientation-2-only file with a nonzero orientation-1 slot", lambda: consume([("junk", mutate(o2_with_junk))], P, N, nP, frozen={67108859: p1txt}, log=quiet))
    expect_fail("residue out of range", lambda: consume([("range", mutate(lambda r: r["per_shape"]["256"][1].__setitem__(3, 67108859)))], P, N, nP, frozen={67108859: p1txt}, log=quiet))
    # synthetic five-prime set with one flipped residue, and with one prime duplicated inconsistently
    Y = Y_of_c(Fraction(9, 512)); pr = random_primes(5, rng); cols = [("s%d" % q, collection_from_Y(Y, q, rng)) for q in pr]
    exp = {q: (9 * pow(512, -1, q)) % q for q in pr}
    bad = copy.deepcopy(cols); bad[2][1]["per_shape"]["355"][1][200] = (bad[2][1]["per_shape"]["355"][1][200] + 5) % pr[2]
    expect_fail("five synthetic primes, one residue flipped at the third prime", lambda: consume(bad, P, N, nP, expect=exp, log=quiet))
    dup = copy.deepcopy(cols) + [("dup", copy.deepcopy(bad[2][1]))]
    expect_fail("a prime supplied twice with different residues", lambda: consume(dup, P, N, nP, expect=exp, log=quiet))
    wrongc = dict(exp); wrongc[pr[0]] = (wrongc[pr[0]] + 1) % pr[0]
    expect_fail("frozen/expected residue disagrees at one prime", lambda: consume(cols, P, N, nP, expect=wrongc, log=quiet))
    expect_fail("missing frozen readout", lambda: consume(cols, P, N, nP, log=quiet))

    log("== T4: the bound edge")
    pr = random_primes(5, rng); M = 1
    for q in pr: M *= q
    Bok = (M - 1) // 2
    Yedge = [Bok if r % 3 == 0 else (-Bok if r % 3 == 1 else rng.randrange(-Bok, Bok + 1)) for r in range(262)]
    cols = [("e%d" % q, collection_from_Y(Yedge, q, rng)) for q in pr]
    rec = []
    for r in range(262):
        y, m = (Yedge[r] % pr[0]), pr[0]
        for q in pr[1:]: y, m = crt_pair(y, m, Yedge[r] % q, q)
        y %= M; rec.append(y - M if y > M // 2 else y)
    ok = rec == Yedge; log("  [values +-(M-1)/2 at M = product of 5 primes: centred lift exact] %s" % ("ok" if ok else "WRONG")); results.append(("edge lift", ok))
    Y = Y_of_c(Fraction(9, 512)); colsY = [("b%d" % q, collection_from_Y(Y, q, rng)) for q in pr]; exp = {q: (9 * pow(512, -1, q)) % q for q in pr}
    expect_ok("declared bound (M-1)/2: M > 2 bound, lift and projection run", lambda: consume(colsY, P, N, nP, bound=Bok, expect=exp, log=quiet),
              lambda s: s["verdict"] == "lifted" and s["c"] == "9/512")
    expect_ok("declared bound (M+1)/2: modulus insufficient", lambda: consume(colsY, P, N, nP, bound=(M + 1) // 2, expect=exp, log=quiet),
              lambda s: s["verdict"] == "modulus insufficient")
    vmax = max(abs(y) for y in Y)
    expect_ok("declared bound = max |D_X X_2| exactly", lambda: consume(colsY, P, N, nP, bound=vmax, expect=exp, log=quiet), lambda s: s["verdict"] == "lifted" and s["c"] == "9/512")
    expect_fail("declared bound = max |D_X X_2| - 1 (a lifted value exceeds the declared bound)", lambda: consume(colsY, P, N, nP, bound=vmax - 1, expect=exp, log=quiet))
    four = pr[:4]; M4 = four[0] * four[1] * four[2] * four[3]
    expect_ok("four primes with the default orientation-2 bound (%d bits vs %d): modulus insufficient" % (M4.bit_length(), (2 * BOUND_O2).bit_length()),
              lambda: consume(colsY[:4], P, N, nP, expect=exp, log=quiet), lambda s: s["verdict"] == "modulus insufficient")
    # the five smallest primes above 6e7 that are coprime to D_X: product just above 2 * default bound?
    small = []; q = 60000001
    while len(small) < 5:
        if is_prime(q) and D_X % q: small.append(q)
        q += 2
    Ms = small[0] * small[1] * small[2] * small[3] * small[4]
    log("  five smallest primes above 6e7: product %d bits; > 2 * default bound: %s" % (Ms.bit_length(), Ms > 2 * BOUND_O2))
    colsS = [("m%d" % q, collection_from_Y(Y, q, rng)) for q in small]; expS = {q: (9 * pow(512, -1, q)) % q for q in small}
    expect_ok("five smallest primes above 6e7 with the default bound: lifted, c = 9/512", lambda: consume(colsS, P, N, nP, expect=expS, log=quiet),
              lambda s: s["verdict"] == "lifted" and s["c"] == "9/512")

    log("== T5: two-prime scalar reconstruction (Addendum 05 numbers)")
    x, m = crt_pair(40501245, 67108859, 22413303, 67108837); B = isqrt((m - 1) // 2); cand = ratrecon(x, m, B)
    ok = (x == 2401332250017864 and m == 4503597479886983 and B == 47453121 and cand == Fraction(9, 512) and 512 * x - 9 == 273 * m)
    log("  x = %d mod %d, B = %d, candidate %s, 512x - 9 = 273 M: %s -> %s" % (x, m, B, cand, 512 * x - 9 == 273 * m, "ok" if ok else "WRONG")); results.append(("addendum-05", ok))
    x2, _ = crt_pair(72, 67108859, 72, 67108837); ok2 = ratrecon(x2, m, B) == 72
    log("  control: residues of 72 at both primes reconstruct to %s -> %s" % (ratrecon(x2, m, B), "ok" if ok2 else "WRONG")); results.append(("control 72", ok2))

    npass = sum(1 for _, ok in results if ok)
    log("== self-test summary: %d of %d checks as required" % (npass, len(results)))
    return npass == len(results)


def main():
    a = sys.argv[1:]
    def opt(k, default=None, many=False):
        vals = []
        while k in a:
            i = a.index(k); vals.append(a[i + 1]); del a[i:i + 2]
        return vals if many else (vals[-1] if vals else default)
    paths = dict(DEF)
    for k in ("P", "fixture", "ell", "npz"): paths[k] = opt("--" + k, paths[k])
    bound = int(opt("--bound", BOUND_O2)); dx = int(opt("--dx", D_X)); jout = opt("--json"); seed = int(opt("--seed", 20261126))
    frozen = {int(v.split("=", 1)[0]): v.split("=", 1)[1] for v in opt("--frozen", many=True)}
    expect = {int(v.split("=", 1)[0]): int(v.split("=", 1)[1]) for v in opt("--expect-c", many=True)}
    nofrozen = "--no-frozen" in a; a = [x for x in a if x != "--no-frozen"]
    st = "--selftest" in a; a = [x for x in a if x != "--selftest"]
    log = lambda m: print(m, flush=True)
    log("consume.py sha256 %s; python %s" % (sha256(os.path.abspath(__file__)), sys.version.split()[0]))
    try:
        P, N, nP = load_static(paths, log)
        check_package_detectors(N, P, paths["npz"], log)
        if st: sys.exit(0 if selftest(seed, log, P, N, nP, paths) else 1)
        if not a: print(__doc__); sys.exit(2)
        cols = [(os.path.relpath(f, WORK) if os.path.abspath(f).startswith(WORK) else f, json.load(open(f))) for f in a]
        for f in a: log("collection %s sha256 %s" % (f, sha256(f)))
        s = consume(cols, P, N, nP, bound=bound, dx=dx, frozen=frozen, expect=expect, require_frozen=not nofrozen, log=log)
        log("VERDICT: %s" % (s["verdict"] if s["verdict"] != "lifted" else "lifted; c = %s; all 31 conditions hold over Q" % s["c"]))
        if jout: json.dump(s, open(jout, "w"), indent=1)
    except Fail as e:
        log("FAILED: %s" % e); sys.exit(1)


if __name__ == "__main__": main()
