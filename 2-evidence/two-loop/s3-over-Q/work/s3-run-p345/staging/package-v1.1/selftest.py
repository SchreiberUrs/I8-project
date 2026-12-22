#!/usr/bin/env python3
"""Self-tests of the package (numpy only).   python3 i8theta.py selftest     or     python3 selftest.py make-golden [FILE]

Version 1.1: the tests run at the prime of PRIME.txt (or I8_PRIME).  Part 2 uses golden_<prime>.json; part 6 is new.

1. kernel: the compiled numerator polynomial, evaluated at random loop offsets, against a direct numpy evaluation of the
   same contraction of vertex tensors (independent code).
2. golden: complete results of fixed placements against golden.json.  The golden values were produced on the author's
   machine, where the same driver agreed with an independent symbolic program on every configuration compared (VALIDATION.txt).
3. orbit: a labelled graph has 2 or 4 presentations (hubs exchanged; two paths of equal length exchanged).  The signed
   result must be the same in all of them.  This tests the Wick sign, the Jacobian and the handling of the patterns.
4. plan: the numbers of leg assignments with nonzero Jacobian are 32, 160, 320, 640, 960.
5. skeleton: the anomaly must vanish to first order when the vector leg becomes a linear vector field.  Nine forms sit on a theta
   graph; the vector vertex, at zero momentum, is inserted on each of the 12 edges; different edges give different shapes.  The
   signed sum over the insertions, with the Jacobian differentiated in the vector's momentum, must be zero for every skeleton, while
   the parts of the single shapes are not zero and the same sum without the chart sign is not zero.  Generic momenta.  This is the
   one test that compares the five shapes with each other: their relative signs and normalizations, the chart sign and the
   orientation of the Jacobian.  (It needs larger tables than the production kernel has; a second kernel is built for it.)
7. chain: synthetic results with a planted constant are made at the three primes that have a detector file; the readout
   must find the planted signs and constant at each prime, and reconstruct.py must return the planted fraction from two
   and from three primes.  Controls: a different constant at one prime, and a result that violates the conditions.
6. primes: the golden placements are computed at eight primes, among them the prime 67108859 of version 1.0, where the
   values must equal the stored ones of version 1.0.  Every value (S3 on all rows and both orientations, and the Ward sums)
   is reconstructed as a fraction from seven primes and must have the right residue at the eighth.  So the values at
   different primes are reductions of the same rational numbers.  Controls: with one residue changed the test must fail.
"""
import sys, os, json, time, subprocess, tempfile
import numpy as np
import i8theta as T
from reconstruct import crt, rational, residue
PRIMES_TEST = (67108859, 67108837, 67108819, 67108777, 67108763, 67108757, 67108753, 67108747)       # the first is the prime of version 1.0
P = T.P; E5 = np.eye(5, dtype=np.int64)

def numerator_numpy(shape, H1, H2, kinds, place, pol, y):
    """direct evaluation at one point y (3, 5); all sums stay below 2^63 because P < 2^26"""
    m = [L - 1 for L in shape]; mom = T.MOM; y = np.asarray(y, dtype=np.int64) % P; C = []; Q = []
    for a in range(3):
        out = E5.copy(); acc = np.zeros(5, dtype=np.int64)
        for kind, leg in zip(kinds[a], place[a]):
            h = mom[leg] % P; pl = pol[leg] % P; kin = (acc + y[a]) % P; acc = acc + mom[leg]; kout = (acc + y[a]) % P
            if kind == "B": M = (np.outer(h, pl) - np.outer(pl, h)) % P
            elif kind == "J": M = (-np.einsum("ilm,l->im", np.einsum("ijklm,j,k->ilm", T.EPS, h, pl) % P, kout)) % P
            else:
                p = (-kout) % P if kind == "Sp" else kin; R = (np.outer(p, pl) - int(p @ pl % P) * E5) % P
                M = R if kind == "Sp" else R.T
            out = out @ M % P
        C.append(out); Q.append(acc % P)
    def hub(H, p):
        if H[0] == "J": return np.einsum("ijklm,j,l->ikm", T.EPS, p[1], p[2]) % P
        g = H[1]; a1, a2 = [a for a in range(3) if a != g]; X = np.zeros((5, 5, 5), dtype=np.int64)
        for i in range(5): X[i, :, :] += int(p[g][i]) * E5; X[:, i, :] -= int(p[g][i]) * E5
        perm = [0, 0, 0]; perm[a1], perm[a2], perm[g] = 0, 1, 2
        return np.transpose(X % P, perm)
    T1 = hub(H1, [(-v) % P for v in y]); T2 = hub(H2, [(Q[a] + y[a]) % P for a in range(3)])
    X = np.einsum("abc,ad->dbc", T1, C[0]) % P; X = np.einsum("dbc,be->dec", X, C[1]) % P; X = np.einsum("dec,cf->def", X, C[2]) % P
    return int(np.einsum("def,def->", X % P, T2) % P) if True else 0

def kernel_poly(shape, H1, H2, kinds, place, pol):
    m = np.array([L - 1 for L in shape], dtype=np.int32); hubs = np.array([int(H1[0] == "J"), H1[1] or 0, int(H2[0] == "J"), H2[1] or 0], dtype=np.int32)
    kk = np.array([T.KIND[k] for a in range(3) for k in kinds[a]], dtype=np.int32); ll = np.array(T.flat(place), dtype=np.int32); counts = np.zeros(1, dtype=np.int64)
    T.lib.union_reset(); n = T.lib.numerators(m, hubs, kk, ll, T.MOMP, np.ascontiguousarray(pol[None] % P), 1, T.OI, T.OC, counts, T.CAP); assert n >= 0
    keys = np.zeros(int(T.lib.union_size()), dtype=np.uint64)
    if len(keys): T.lib.union_keys(keys)
    return [(int(keys[T.OI[t]]), int(T.OC[t])) for t in range(int(n))]

def sample_placements(per_shape, seed):
    rng = np.random.default_rng(seed); out = []
    for si, shape in enumerate(T.SHAPES):
        asg = T.assignments(shape); k = 0
        while k < per_shape:
            A, B, C = asg[int(rng.integers(len(asg)))]; pl = tuple(tuple(int(x) for x in rng.permutation(s)) for s in (A, B, C))
            pl = min(T.orbit(shape, pl), key=T.flat); out.append((shape, pl)); k += 1
    return out

def skeleton_identity(seed=7):
    """for three skeletons that link all five shapes: (zero by the rule, nonzero without the chart sign, parts nonzero, shapes)"""
    save = (T.lib, T.MOM, T.MOMP); rng = np.random.default_rng(seed); ncfg = 2; out = []
    try:
        T.lib = T.load_kernel(big=True)
        for n in ((2, 3, 4), (1, 4, 4), (0, 4, 5)):
            while True:                                                 # nine forms with momenta summing to zero; the vector (leg 9) at zero momentum
                mom = np.zeros((10, 5), dtype=np.int64); mom[:8] = rng.integers(-2, 3, size=(8, 5)); mom[8] = -mom[:8].sum(axis=0)
                if all(mom[i].any() for i in range(9)) and abs(mom).max() <= 5: break
            kappa = rng.integers(-2, 3, size=5); kappa[0] = 1; momk = mom.copy(); momk[9] = kappa
            pol = rng.integers(-2, 3, size=(ncfg, 10, 5)); pol[:, 9, 0] = -(pol[:, 9, 1:] * kappa[1:]).sum(axis=1); assert not (pol[:, 9] @ kappa).any()
            T.MOM = mom; T.MOMP = np.ascontiguousarray(mom % P); pols = np.ascontiguousarray(pol % P)
            it = iter(int(x) for x in rng.permutation(9)); forms = [[next(it) for _ in range(n[a])] for a in range(3)]
            rule = np.zeros(ncfg, dtype=np.int64); nochart = np.zeros(ncfg, dtype=np.int64); part = {}
            for r in range(3):
                for i in range(n[r] + 1):
                    m = [n[a] + (a == r) for a in range(3)]
                    if max(m) > 5: continue                             # six rows on one path are dependent
                    shape = tuple(t + 1 for t in m); place = tuple(tuple(forms[a][:i] + [9] + forms[a][i:]) if a == r else tuple(forms[a]) for a in range(3))
                    Dp = T.jacobian(place, momk)                        # the Jacobian with the vector's row replaced by v_r (x) kappa
                    if Dp == 0: continue
                    pats = T.patterns(shape).get((r, i), []); signed = np.zeros(ncfg, dtype=np.int64)
                    for (H1, H2, kinds, sg), v in zip(pats, T.values_safe(shape, place, [(H1, H2, kinds, pols) for H1, H2, kinds, sg in pats], {})): signed = (signed + sg * v) % P
                    chart = (-1) ** m[1]; key = tuple(sorted(shape))
                    rule = (rule + chart * Dp % P * signed) % P; nochart = (nochart + Dp * signed) % P; part[key] = (part.get(key, 0) + chart * Dp % P * signed) % P
            out.append((n, bool((rule == 0).all()), bool(nochart.all()), all(bool(v.all()) for v in part.values()), sorted(part)))
    finally:
        T.lib, T.MOM, T.MOMP = save
    return out

def golden_data():
    cfg = T.ward_configs(); out = []
    for shape, pl in sample_placements(1, 5):
        s, _ = T.s3_placement(shape, pl, {}); w, _ = T.ward_placement(shape, pl, {}, cfg)
        out.append({"shape": list(shape), "placement": [list(p) for p in pl], "s3": s.tolist(), "ward": w.tolist()})
    return out

def golden_file(p): return os.path.join(T.HERE, "golden_%d.json" % p)

def cross_prime():
    """(values tested, consistent, largest height in bits, stored values of version 1.0 reproduced, control failed as it must)"""
    primes = list(PRIMES_TEST) if P in PRIMES_TEST else [P] + list(PRIMES_TEST[:-1]); data = {}
    with tempfile.TemporaryDirectory() as tmp:
        for p in primes:
            f = os.path.join(tmp, "g%d.json" % p)
            subprocess.check_call([sys.executable, "-B", os.path.join(T.HERE, "selftest.py"), "make-golden", f], env=dict(os.environ, I8_PRIME=str(p)), stdout=subprocess.DEVNULL)
            data[p] = json.load(open(f)); assert data[p]["prime"] == p
    flat = {p: [v for c in data[p]["cases"] for key in ("s3", "ward") for row in c[key] for v in row] for p in primes}
    old = json.load(open(golden_file(T.PRIME_OF_S3))); same = data[T.PRIME_OF_S3]["cases"] == old["cases"]
    use, last = primes[:-1], primes[-1]; n = good = 0; height = 0; ctl = None
    for i in range(len(flat[last])):
        f = rational(*crt([(p, flat[p][i]) for p in use])); n += 1
        if f is None: continue
        good += residue(f, last) == flat[last][i]; height = max(height, abs(f.numerator).bit_length(), f.denominator.bit_length())
        if ctl is None and flat[use[0]][i]:                                 # control: one residue changed by one
            g = rational(*crt([(p, (flat[p][i] + (p == use[0])) % p) for p in use])); ctl = g is None or residue(g, last) != flat[last][i]
    return n, good, height, same, bool(ctl), primes

def chain_test():
    """readout and reconstruct on synthetic results at several primes: (cases, good, controls rejected)"""
    import readout as R
    from fractions import Fraction
    primes = [p for p in PRIMES_TEST if os.path.exists(os.path.join(T.HERE, "detector_%d.npz" % p))]; assert len(primes) >= 3
    def result(p, c, tau, seed, spoil=False):
        R.setup(p); rng = np.random.default_rng(seed); cp = residue(c, p)
        A = (cp * R.PV + R.matmul(R.M, rng.integers(0, p, size=(430, 1)))[:, 0]) % p
        if spoil: A[int(rng.integers(262))] += 1
        X = {s: rng.integers(0, p, size=(2, 262)) for s in R.SHAPES}; s5 = R.SHAPES[-1]; rest = np.zeros(262, dtype=np.int64); i8 = R.inv(8)
        for s in R.SHAPES[:-1]: rest = (rest + tau[s] * ((X[s][1] - X[s][0]) % p * i8 % p)) % p
        X[s5][1] = (tau[s5] * 8 * ((A - rest) % p) + X[s5][0]) % p
        hyp = [h for h in R.hypotheses(X) if h[2]]
        return (p, hyp[0][3]) if len(hyp) == 1 and hyp[0][0] == -1 and hyp[0][1] == tau else None
    n = good = 0; tau = dict(zip(("166", "256", "346", "355", "445"), (1, -1, -1, 1, -1)))
    for c in (Fraction(72), Fraction(-72), Fraction(-7, 3), Fraction(1000003, 4096)):
        rs = [result(p, c, tau, 11 + i) for i, p in enumerate(primes[:3])]
        for k in (2, 3):
            n += 1; good += all(r is not None for r in rs[:k]) and rational(*crt(rs[:k])) == c
    bad = [result(primes[0], Fraction(72), tau, 5), result(primes[1], Fraction(-72), tau, 6)]          # different constants at the two primes
    ctl1 = rational(*crt(bad)) not in (Fraction(72), Fraction(-72)); ctl2 = result(primes[0], Fraction(72), tau, 7, spoil=True) is None
    return n, good, ctl1 and ctl2

def main():
    if sys.argv[1:2] == ["make-golden"]:
        f = sys.argv[2] if len(sys.argv) > 2 else golden_file(P)
        json.dump({"prime": P, "cases": golden_data()}, open(f, "w")); print("%s written" % f); return
    t0 = time.time(); bad = 0
    ok = [len(T.assignments(s)) for s in T.SHAPES] == [32, 160, 320, 640, 960]; bad += not ok
    print("4. plan: leg assignments by shape %s: %s" % ([len(T.assignments(s)) for s in T.SHAPES], "OK" if ok else "FAIL"))
    rng = np.random.default_rng(3); n = same = 0
    for shape, pl in sample_placements(2, 9):
        where = {l: (a, i) for a in range(3) for i, l in enumerate(pl[a])}
        for o, vlabel in ((1, 8), (2, 9)):
            pol = T.s3_pols(o)[int(rng.integers(1048))]
            for H1, H2, kinds, sg in T.patterns(shape).get(where[vlabel], []):
                poly = kernel_poly(shape, H1, H2, kinds, pl, pol)
                for _ in range(2):
                    y = rng.integers(0, P, size=(3, 5)); yl = [int(t) for t in y.ravel()]; v = 0
                    for key, c in poly:
                        t = c
                        for var in range(15):
                            e = (key >> (4 * var)) & 15
                            if e: t = t * pow(yl[var], e, P) % P
                        v = (v + t) % P
                    n += 1; same += int(v == numerator_numpy(shape, H1, H2, kinds, pl, pol, y))
    bad += n - same; print("1. kernel: %d numerators evaluated at random points, equal to the direct evaluation: %d   (%.0f s)" % (n, same, time.time() - t0))
    if os.path.exists(golden_file(P)):
        g = json.load(open(golden_file(P))); assert g["prime"] == P; new = golden_data(); eq = sum(int(a == b) for a, b in zip(g["cases"], new))
        bad += len(new) - eq; print("2. golden: %d placements (S3 on all 262 rows, and the Ward sums), equal to golden_%d.json: %d   (%.0f s)" % (len(new), P, eq, time.time() - t0))
    else: print("2. golden: no stored values for the prime %d; part 6 compares this prime with the stored values of version 1.0" % P)
    n = same = 0
    for shape, pl in sample_placements(2, 21):
        ref, _ = T.s3_placement(shape, pl, {})
        for other in T.orbit(shape, pl)[1:]:
            r, _ = T.s3_placement(shape, other, {}); n += 1; same += int((r == ref).all() and ref.any())
    bad += n - same; print("3. orbit: %d other presentations compared on all 262 rows and both orientations, equal: %d   (%.0f s)" % (n, same, time.time() - t0))
    sk = skeleton_identity(); shapes = sorted({s for r in sk for s in r[4]}); good = sum(int(r[1] and r[2] and r[3]) for r in sk); linked = len(shapes) == 5
    bad += (len(sk) - good) + (not linked)
    print("5. skeleton: %d skeletons at generic momenta; sum zero by the rule, nonzero without the chart sign, parts of the single shapes nonzero: %d; shapes compared: %d of 5   (%.0f s)"
          % (len(sk), good, len(shapes), time.time() - t0))
    n, good, height, same, ctl, primes = cross_prime(); bad += (n - good) + (not same) + (not ctl)
    print("6. primes: %d values at the primes %s; fractions from seven primes with the right residue at the eighth: %d (largest height %d bits of at most %d);"
          % (n, ", ".join(str(p) for p in primes), good, height, (sum(p.bit_length() for p in primes[:-1]) - 2) // 2))
    print("           stored values of version 1.0 reproduced at %d: %s; control with one residue changed fails: %s   (%.0f s)" % (T.PRIME_OF_S3, same, ctl, time.time() - t0))
    n, good, ctl = chain_test(); bad += (n - good) + (not ctl)
    print("7. chain: synthetic results at three primes, planted constant found by the readout and reconstructed from two and from three primes: %d of %d; controls rejected: %s   (%.0f s)" % (good, n, ctl, time.time() - t0))
    print("package version %s, prime %d; SELFTEST %s" % (T.VERSION, P, "PASSED" if not bad else "FAILED")); sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
