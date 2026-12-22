#!/usr/bin/env python3
"""The constant c of the readout as a rational number, from the readouts at one or more primes (version 1.1).

Strategy agent B, I8 project.  Python standard library only.

    python3 reconstruct.py READOUT_1.json [READOUT_2.json ...] [--expect TARGET]
    python3 reconstruct.py --residues PRIME:RESIDUE [PRIME:RESIDUE ...] [--expect TARGET]
    python3 reconstruct.py --synthetic

TARGET is the pre-registered value of c, a fraction such as 72 or -72.  The package has no default for it: the sign of the
target is decided outside this package (see README.md, "Version 1.1", last paragraph).

READOUT_i.json is written by   python3 readout.py OUT/s3_result.json --json READOUT_i.json   (one file per prime).

What is done.
 1. Every readout must have exactly one passing hypothesis (the 31 conditions hold at that prime), with the same signs.
 2. The residues c_i modulo p_i are combined by the Chinese remainder theorem to c modulo m = p_1 p_2 ...
 3. Rational reconstruction: the fraction n/d with |n| <= B, 0 < d <= B, B = floor(sqrt((m-1)/2)), and n = c d modulo m.
    There is at most one such fraction.  With one prime B = 5792, with two B = 47 453 121, with three B = 3.9 x 10^11.
 4. If --expect is given: the reconstructed fraction must equal it, and it must have the right residue at every prime.

What a result means.  If the true constant is a fraction with numerator and denominator at most B in absolute value, the
reconstruction returns it.  If the true constant has larger height, the reconstruction returns nothing or a wrong
fraction; a wrong fraction of small height, such as -72, appears only if the prime product divides one fixed nonzero
integer: for a constant that is unrelated to the expected value the chance is about 1/m.
The numbers +72 and -72 in the self-test below are planted test values, nothing more.
"""
import sys, json
from fractions import Fraction
from math import isqrt, log10

def crt(residues):
    """residues: list of (p, r) with distinct primes.  Returns (x, m) with x = r modulo p for each, 0 <= x < m."""
    x, m = 0, 1
    for p, r in residues:
        assert m % p, "the primes must be distinct"
        t = (r - x) * pow(m, -1, p) % p; x += m * t; m *= p
    return x % m, m

def rational(x, m):
    """the unique n/d with |n|, d <= sqrt((m-1)/2), gcd(d, m) = 1, n = x d modulo m; None if there is none"""
    B = isqrt((m - 1) // 2); r0, r1, s0, s1 = m, x % m, 0, 1
    while r1 > B:
        q = r0 // r1; r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if s1 == 0 or abs(s1) > B: return None
    f = Fraction(r1, s1)                                  # normalizes the sign and the common factor
    if (f.numerator - x * f.denominator) % m or abs(f.numerator) > B or f.denominator > B: return None
    return f

def residue(f, p): return f.numerator % p * pow(f.denominator % p, -1, p) % p

def combine(residues, expect=None, out=print):
    residues = sorted(residues, reverse=True); ok = True
    out("primes: %s" % ", ".join(str(p) for p, r in residues))
    for p, r in residues:
        f = rational(r, p); out("   p = %d: c = %d modulo p; alone, the fraction of height at most %d in this class: %s" % (p, r, isqrt((p - 1) // 2), f if f is not None else "none"))
    x, m = crt(residues); f = rational(x, m); B = isqrt((m - 1) // 2)
    out("all %d primes together: modulus m with %d bits; height bound B = %d" % (len(residues), m.bit_length(), B))
    out("reconstructed constant: c = %s" % (f if f is not None else "no fraction of height at most B has these residues"))
    if f is not None: out("   then b^3 = -c = %s" % (-f))
    if expect is not None:
        e = Fraction(expect); hit = [residue(e, p) == r for p, r in residues]; ok = all(hit) and f == e
        out("expected constant %s: residue correct at %d of %d primes; reconstruction %s" % (e, sum(hit), len(hit), "EQUAL to it" if f == e else "DIFFERENT"))
        out("chance that a constant unrelated to %s has its residues at all these primes: about 1/m = 10^(-%.1f)" % (e, log10(m)))
        out("RESULT: %s" % ("c = %s CONFIRMED at %d prime(s)" % (e, len(hit)) if ok else "c = %s NOT confirmed" % e))
    return f, ok

def load(path):
    r = json.load(open(path)); assert r["what"] == "I8 readout", path
    return r

def synthetic():
    import random
    rng = random.Random(4); primes = [67108859, 67108837, 67108819, 67108777]; good = n = 0
    for _ in range(2000):                                   # small fractions are found from one, two and three primes
        k = rng.randint(1, 3); ps = primes[:k]; m = 1
        for p in ps: m *= p
        B = isqrt((m - 1) // 2); f = Fraction(rng.randint(-B, B), rng.randint(1, B))
        if any(f.denominator % p == 0 for p in ps): continue
        g = rational(*crt([(p, residue(f, p)) for p in ps])); n += 1; good += g == f
    print("fractions of height at most B recovered from their residues: %d of %d" % (good, n)); ok = good == n
    wrong = n2 = 0
    for _ in range(2000):                                   # a random residue class almost never contains -72
        n2 += 1; wrong += rational(*crt([(p, rng.randrange(p)) for p in primes[:2]])) == Fraction(-72)
    print("random residues at two primes that reconstruct to -72: %d of %d" % (wrong, n2)); ok &= wrong == 0
    f, o = combine([(p, residue(Fraction(-72), p)) for p in primes[:2]], Fraction(-72), out=lambda s: None); ok &= o and f == -72
    f, o = combine([(primes[0], residue(Fraction(-72), primes[0])), (primes[1], residue(Fraction(72), primes[1]))], Fraction(-72), out=lambda s: None); ok &= not o
    f, o = combine([(p, residue(Fraction(-9, 2), p)) for p in primes[:2]], Fraction(-72), out=lambda s: None); ok &= (not o) and f == Fraction(-9, 2)
    print("planted -72 confirmed; planted sign error at the second prime rejected; planted -9/2 reconstructed and rejected against -72: %s" % ok)
    print("RECONSTRUCT SELFTEST %s" % ("PASSED" if ok else "FAILED")); return ok

if __name__ == "__main__":
    a = sys.argv[1:]; expect = Fraction(a[a.index("--expect") + 1]) if "--expect" in a else None
    if "--expect" in a: i = a.index("--expect"); a = a[:i] + a[i + 2:]
    if a[:1] == ["--synthetic"]: sys.exit(0 if synthetic() else 1)
    elif a[:1] == ["--residues"]:
        f, ok = combine([tuple(int(t) for t in s.split(":")) for s in a[1:]], expect); sys.exit(0 if ok else 1)
    elif a:
        rs = [load(p) for p in a]; bad = [r for r in rs if r["passing_hypotheses"] != 1 or not r["complete"]]
        for r in rs: print("prime %d (package %s, orientations %s): passing hypotheses %d%s" % (r["prime"], r["package_version"], r["orientations"], r["passing_hypotheses"], "" if r["passing_hypotheses"] != 1 else "; signs %s, eps %s, c = %d" % (r["signs"], r["eps"], r["c"])))
        if bad: print("RESULT: a result is incomplete, or the 31 conditions do not hold with exactly one hypothesis at every prime; no reconstruction."); sys.exit(1)
        if len({json.dumps(r["signs"], sort_keys=True) for r in rs}) != 1: print("RESULT: the passing hypotheses have different signs at different primes; no reconstruction."); sys.exit(1)
        f, ok = combine([(r["prime"], r["c"]) for r in rs], expect); sys.exit(0 if ok else 1)
    else: print(__doc__)
