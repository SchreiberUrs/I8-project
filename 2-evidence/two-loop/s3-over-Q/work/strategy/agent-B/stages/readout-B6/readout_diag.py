#!/usr/bin/env python3
"""readout_diag.py -- agent B (B6): diagnostics of the S3 readout beyond the package's readout.py (which it imports from pkg/).
Usage: readout_diag.py OUT/s3_result.json"""
import sys, os, json, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'pkg'))
import readout as R
P = R.P; inv = R.inv
r = json.load(open(sys.argv[1])); assert r['prime'] == P and r['mode'] == 's3' and r['complete'] and r['package_version'] == '1.0'
X = {s: np.array(v, dtype=np.int64) % P for s, v in r['per_shape'].items()}
print('# readout_diag.py', sys.argv[1], '; prime', P)
print('1. orientation-even part X[s][first] + X[s][second], per shape: zero entries of 262 | N.(even) zero entries of 32')
for s in R.SHAPES:
    ev = (X[s][0] + X[s][1]) % P; nev = R.matmul(R.N, ev[:, None])[:, 0]
    print('   shape', s, ':', int((ev == 0).sum()), 'of 262 |', int((nev == 0).sum()), 'of 32 ; non-zero entries of X[first], X[second]:', int((X[s][0] != 0).sum()), int((X[s][1] != 0).sum()))
print('2. orientation-odd part (X[s][second] - X[s][first])/8, per shape: N.(odd) non-zero entries of 32, and whether it is proportional to N.P alone')
i8 = inv(8); j0 = int(np.nonzero(R.DP)[0][0]); parts = {}
for s in R.SHAPES:
    od = (X[s][1] - X[s][0]) % P * i8 % P; nod = R.matmul(R.N, od[:, None])[:, 0]; parts[s] = nod
    c = int(nod[j0]) * inv(R.DP[j0]) % P
    print('   shape', s, ':', int((nod != 0).sum()), 'of 32 ; conditions satisfied by this shape alone:', int(((nod - c * R.DP) % P == 0).sum()), 'of 32')
print('3. eps = -1, all 16 sign patterns: conditions satisfied of 32')
hyp = R.hypotheses({s: X[s] for s in R.SHAPES})
for eps, tau, ok, c, n in hyp:
    if eps == -1: print('   ', ' '.join('%s%s' % ('+' if t > 0 else '-', s) for s, t in tau.items()), ':', n, 'PASS c = %d' % c if ok else '')
tot = sum(parts.values()) % P; c = int(tot[j0]) * inv(R.DP[j0]) % P
print('4. expected hypothesis: c =', c, '; -c =', (-c) % P, '; N.P non-zero entries:', int((R.DP != 0).sum()), 'of 32 ; N.A non-zero entries:', int((tot != 0).sum()))
print('   target of Addendum 04: c = +72 mod p ->', 72, '; opposite sign ->', (-72) % P, '; c == 72:', c == 72, '; c == -72:', c == (-72) % P)
def recon(x, bound):
    """all (n, d) with n = x d mod p, |n| <= bound, 0 < d <= bound, from the Euclidean remainder sequence"""
    out = []; r0, r1, t0, t1 = P, x % P, 0, 1
    while r1:
        if r1 <= bound and abs(t1) <= bound: out.append((r1 if t1 > 0 else -r1, abs(t1)))
        q = r0 // r1; r0, r1, t0, t1 = r1, r0 - q * r1, t1, t0 - q * t1
    return out
print('5. rational reconstruction n/d of c with |n|, d <= 5792 (sqrt(p/2)); a unique small fraction would be meaningful only far below this bound:', recon(c, 5792))
print('   of c/72:', recon(c * inv(72) % P, 5792), '; of 72/c:', recon(72 * inv(c) % P, 5792))
small = []
for a in range(-40, 41):
    for b in range(-12, 13):
        v = c * pow(2, a % (P - 1), P) * pow(3, b % (P - 1), P) % P
        v = v if v <= P // 2 else v - P
        if abs(v) <= 2000: small.append((a, b, v))
print('6. c * 2^a * 3^b with |a| <= 40, |b| <= 12 and absolute value <= 2000 (3321 pairs tested; about %.2f expected by chance):' % (3321 * 4001 / P), small)
