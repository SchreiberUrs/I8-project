#!/usr/bin/env python3
"""followup1_tests.py -- tests of consume.py with two (denominator, bound) pairs (crt-consumer-G1/inbox/FOLLOWUP-001.md).

G1, 26 Nov 2026. consume.py is used unchanged (its SHA-256 is sealed in outbox/COMMIT-crt-consumer.txt); it already takes the
denominator (--dx / dx=) and the bound (--bound / bound=) as parameters. This driver only adds tests.

    python3 -I -B followup1_tests.py [seed]

Pairs:
  OLD   = (D_X = 15559084148402995200000, bound 53249157199923447662626928276275200000)   REPORT-char0 sections 1-2 (reported)
  SHARP = (d = 2417884094545920000, B = 4783217051294004635153056990494)               FOLLOWUP-001: char0's sharper sealed
                                                                                        certificate, under audit (reported)
"""
import sys, os, random
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import consume as C

OLD = ("OLD", C.D_X, C.BOUND_O2)
SHARP = ("SHARP", 2417884094545920000, 4783217051294004635153056990494)
FOUR = [67108859, 67108837, 67108819, 67108777]


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261127
    rng = random.Random(seed); log = lambda m: print(m, flush=True); quiet = lambda *a, **k: None; res = []
    log("consume.py sha256 %s; followup1_tests.py sha256 %s; seed %d" % (C.sha256(os.path.join(HERE, "consume.py")), C.sha256(os.path.abspath(__file__)), seed))
    P, N, nP = C.load_static(dict(C.DEF), log)

    def rec(name, ok): log("  [%s] %s" % (name, "ok" if ok else "WRONG")); res.append((name, ok))

    def run_ok(name, cols, pair, check, **kw):
        try: s = C.consume(cols, P, N, nP, dx=pair[1], bound=pair[2], log=quiet, **kw)
        except C.Fail as e: log("  [%s] unexpected failure: %s" % (name, e)); res.append((name, False)); return
        rec(name, check(s))

    def run_fail(name, cols, pair, must, **kw):
        try: C.consume(cols, P, N, nP, dx=pair[1], bound=pair[2], log=quiet, **kw)
        except C.Fail as e:
            ok = must in str(e); log("  [%s] failed loudly%s: %s" % (name, "" if ok else " BUT NOT AT THE REQUIRED STEP (%r)" % must, e)); res.append((name, ok)); return
        log("  [%s] DID NOT FAIL" % name); res.append((name, False))

    def Y_of_c(c, d):
        Y = [4 * d * c * x for x in P]
        if any(y.denominator != 1 for y in Y): raise SystemExit("planted c = %s does not give integral d X_2 for d = %d" % (c, d))
        return [int(y) for y in Y]

    def lift_ref(Y, primes):                       # a second, plain CRT for the comparison
        M = 1
        for q in primes: M *= q
        out = []
        for y in Y:
            x = 0
            for q in primes:
                Mq = M // q; x += (y % q) * Mq * pow(Mq, -1, q)
            x %= M; out.append(x - M if x > M // 2 else x)
        return out

    for q in FOUR: assert C.is_prime(q), q
    M4 = FOUR[0] * FOUR[1] * FOUR[2] * FOUR[3]
    log("four primes %s: product M4 = %d (%d bits); 2B(SHARP) = %d (%d bits); 2B < M4: %s; 2*bound(OLD) = %d bits; < M4: %s"
        % (FOUR, M4, M4.bit_length(), 2 * SHARP[2], (2 * SHARP[2]).bit_length(), 2 * SHARP[2] < M4, (2 * OLD[2]).bit_length(), 2 * OLD[2] < M4))
    rec("M4 = 20282360037730328997864673906829 as stated in FOLLOWUP-001", M4 == 20282360037730328997864673906829)
    fifth = C.random_primes(1, rng, avoid=FOUR)[0]; FIVE = FOUR + [fifth]
    log("fifth prime (random in (6e7, 2^26)): %d" % fifth)

    for pair in (OLD, SHARP):
        tag, d, B = pair
        log("== pair %s: denominator %d, bound %d" % (tag, d, B))
        for c in (Fraction(9, 512), Fraction(-1, 3)):
            Y = Y_of_c(c, d); assert max(abs(y) for y in Y) <= B
            for primes in (FOUR, FIVE):
                cols = [("%s-%d" % (tag, q), C.collection_from_Y(Y, q, rng, dx=d)) for q in primes]
                exp = {q: c.numerator * pow(c.denominator, -1, q) % q for q in primes}
                M = 1
                for q in primes: M *= q
                if M > 2 * B:
                    run_ok("%s, planted c = %s, %d primes: lifted, exact c and 31 conditions" % (tag, c, len(primes)), cols, pair,
                           lambda s, c=c, Y=Y: s["verdict"] == "lifted" and s["c"] == str(c) and s["failing_conditions"] == 0 and [int(y) for y in s["Y"]] == Y, expect=exp)
                else:
                    run_ok("%s, planted c = %s, %d primes: modulus insufficient (%d bits <= %d)" % (tag, c, len(primes), M.bit_length(), (2 * B).bit_length()), cols, pair,
                           lambda s: s["verdict"] == "modulus insufficient", expect=exp)
        # three primes: insufficient for both pairs
        Y = Y_of_c(Fraction(9, 512), d); cols = [("%s3-%d" % (tag, q), C.collection_from_Y(Y, q, rng, dx=d)) for q in FOUR[:3]]
        run_ok("%s, three primes: modulus insufficient" % tag, cols, pair, lambda s: s["verdict"] == "modulus insufficient",
               expect={q: 9 * pow(512, -1, q) % q for q in FOUR[:3]})
        # bound edge: just inside and just outside [-B, B], at the smallest sufficient set of this list (four for SHARP, five for OLD)
        primes = FOUR if M4 > 2 * B else FIVE
        inside = [B if r % 4 == 0 else (-B if r % 4 == 1 else rng.randrange(-B, B + 1)) for r in range(262)]
        cols = [("%sin-%d" % (tag, q), C.collection_from_Y(inside, q, rng, dx=d)) for q in primes]
        rec("%s, %d primes: plain CRT recovers a vector with entries +-B exactly" % (tag, len(primes)), lift_ref(inside, primes) == inside)
        run_fail("%s, %d primes: entries +-B (just inside) pass the lift; the random vector then fails proportionality over Q" % (tag, len(primes)),
                 cols, pair, "exact projection", require_frozen=False, modular_gate=False)
        for sgn in (+1, -1):
            out = list(inside); out[123] = sgn * (B + 1)
            cols = [("%sout-%d" % (tag, q), C.collection_from_Y(out, q, rng, dx=d)) for q in primes]
            run_fail("%s, %d primes: one entry %s(B+1) (just outside) must be refused" % (tag, len(primes), "+" if sgn > 0 else "-"),
                     cols, pair, "exceeds the declared bound", require_frozen=False, modular_gate=False)

    # the wrong pair on data made with the other denominator: OLD data read with SHARP's bound at four primes
    Y = Y_of_c(Fraction(9, 512), OLD[1]); cols = [("x-%d" % q, C.collection_from_Y(Y, q, rng, dx=OLD[1])) for q in FOUR]
    log("== cross-check: data with D_X-scaled integers of size %d bits read with the SHARP pair at four primes" % max(abs(y) for y in Y).bit_length())
    ratio = Fraction(OLD[1], SHARP[1]); log("  D_X / d = %s" % ratio)
    run_ok("OLD-denominator data, SHARP pair, four primes (d X_2 = Y/(D_X/d) is within B): lifted, c = 9/512", cols, SHARP,
           lambda s: s["verdict"] == "lifted" and s["c"] == "9/512", expect={q: 9 * pow(512, -1, q) % q for q in FOUR})

    n = sum(ok for _, ok in res)
    log("== followup-1 summary: %d of %d checks as required" % (n, len(res)))
    sys.exit(0 if n == len(res) else 1)


if __name__ == "__main__": main()
