"""Parity-aware sign fit for the 64 splits (magnitude already uniform 1/4)."""
from itertools import product
import g2common as g
import insertion_map as im
odd = im.odd
data = {}
for J in range(64):
    X = im.include('m', {}, {4: 1}, J); Y = im.include('g', {}, {4: 1}, 63 ^ J)
    fs_e = fs_o = sf_e = sf_o = 0
    for (t, k), v in X.items():
        if not t.startswith('K'):
            w = v*Y.get(('K'+t, k), 0)
            if t in odd: fs_o += w
            else: fs_e += w
        else:
            w = v*Y.get((t[1:], k), 0)
            if t[1:] in odd: sf_o += w
            else: sf_e += w
    data[J] = (fs_e, fs_o, sf_e, sf_o)
def bl(m): return [i for i in range(6) if m >> i & 1]
fns = {'1': lambda n: 1, '(-1)^n': lambda n: (-1)**n, 'n(n-1)/2': lambda n: (-1)**(n*(n-1)//2), 'n(n+1)/2': lambda n: (-1)**(n*(n+1)//2)}
found = []
for s in product((1, -1), repeat=4):
    for order in ('J,Jc', 'Jc,J'):
        for fn, f in fns.items():
            ks = set()
            for J, (a, b, c, d) in data.items():
                v = s[0]*a + s[1]*b + s[2]*c + s[3]*d
                seq = bl(J)+bl(63 ^ J) if order == 'J,Jc' else bl(63 ^ J)+bl(J)
                ks.add(v/(g.perm_sign(seq)*f(len(bl(J)))))
            if len(ks) == 1: found.append((s, order, fn, ks))
print('nonzero component types used:', {k for J, t in data.items() for k, x in zip(('fs_even', 'fs_odd', 'sf_even', 'sf_odd'), t) if x})
print('consistent sign rules:', found[:8], ' count', len(found))
