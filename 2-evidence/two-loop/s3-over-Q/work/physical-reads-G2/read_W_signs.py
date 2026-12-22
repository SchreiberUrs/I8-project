"""Do the 64 split values of omega(I_J mu, I_Jc gamma) form one oriented spectator volume?"""
from fractions import Fraction as F
import g2common as g
import insertion_map as im
vals = {}
for J in range(64):
    X = im.include('m', {}, {4: 1}, J); Y = im.include('g', {}, {4: 1}, 63 ^ J)
    a = sum(v*Y.get(('K'+t, k), 0) for (t, k), v in X.items() if not t.startswith('K'))
    b = sum(v*Y.get((t[1:], k), 0) for (t, k), v in X.items() if t.startswith('K'))
    vals[J] = a + b
def bl(m): return [i for i in range(6) if m >> i & 1]
best = []
for order in ('J,Jc', 'Jc,J'):
    for name, f in (('1', lambda n: 1), ('(-1)^n', lambda n: (-1)**n), ('(-1)^{n(n-1)/2}', lambda n: (-1)**(n*(n-1)//2)),
                    ('(-1)^{n(n+1)/2}', lambda n: (-1)**(n*(n+1)//2))):
        ks = set()
        for J, v in vals.items():
            seq = bl(J) + bl(63 ^ J) if order == 'J,Jc' else bl(63 ^ J) + bl(J)
            ks.add(v / (g.perm_sign(seq) * f(len(bl(J)))))
        best.append((len(ks), order, name, sorted(ks)))
for b in sorted(best)[:4]: print(b)
