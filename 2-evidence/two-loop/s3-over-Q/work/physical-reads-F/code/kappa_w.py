"""kappa_W: own read-out of the CJS Darboux pairing between full lifts of unit mu and unit gamma (h=0),
over all 64 complementary spectator splits. Spectator bits (b1..b5,t) = bits 0..5."""
from fractions import Fraction as F
from itertools import combinations
from fr_common import im, perm_sign
def shuffle_sign(J1, J2):
    s1 = [i for i in range(6) if J1 >> i & 1]; s2 = [i for i in range(6) if J2 >> i & 1]
    return perm_sign(s1 + s2)
def pair_terms(X, Y):
    FK = sum(v * Y.get(('K' + t, k), 0) for (t, k), v in X.items() if not t.startswith('K'))
    KF = sum(v * Y.get((t[1:], k), 0) for (t, k), v in X.items() if t.startswith('K'))
    return F(FK), F(KF)
import sys
i = int(sys.argv[1]) if len(sys.argv) > 1 else 4      # holomorphic direction (0-based)
jg = int(sys.argv[2]) if len(sys.argv) > 2 else i     # gamma polarization index (control if != i)
rows = []
for J1 in range(64):
    J2 = 63 ^ J1
    Lm = im.include('m', {}, {i: 1}, J1)
    Lg = im.include('g', {}, {jg: 1}, J2)
    fk, kf = pair_terms(Lm, Lg)
    if fk or kf: rows.append((J1, J2, fk, kf, shuffle_sign(J1, J2)))
for r in rows: print('J_mu=%2d J_ga=%2d  F.K=%s  K.F=%s  shuffle=%+d  (F.K)/sh=%s (K.F)/sh=%s' % (r[0], r[1], r[2], r[3], r[4], r[2]*r[4], r[3]*r[4]))
print('nonzero splits:', len(rows))
