"""Stage 8 §4, own enumeration: four-slot quartic cochains at weights (8, 0), r = 0 (Koszul degree), from the stated
bottom weights. Engineering: mu -1/2, gamma -1, b -3/2; b-spectator +1/2, t +1/2, derivative +1, Koszul var +1/2.
Diagonal: mu -7/2, gamma -4, b -15/2; b-spectator +3/2, t +5/2, derivative +1, Koszul var +7/2."""
from fractions import Fraction as F
rows = []
for u in range(5):
    for g in range(5 - u):
        s = 4 - u - g
        for l in range(6):
            for t in (0, 1):
                for r in range(6):
                    # engineering: sum bottom + (l+t+r)/2 + d = 8 ; diagonal: ... + 3l/2 + 5t/2 + d + 7r/2 = 0
                    d = 8 - (F(-1, 2) * u - g - F(3, 2) * s) - F(l + t + r, 2)
                    diag = F(-7, 2) * u - 4 * g - F(15, 2) * s + F(3, 2) * l + F(5, 2) * t + d + F(7, 2) * r
                    if diag != 0 or d.denominator != 1 or d < 0: continue
                    rows.append((u, g, s, l, t, r, int(d)))
print('weight-admissible (u,g,s,l,t,r,d):', len(rows))
for row in rows: print('  ', row, ' d-g =', row[6] - row[1])
r0 = [x for x in rows if x[5] == 0]
print('r = 0 rows:', len(r0))
ok = True
for (u, g, s, l, t, r, d) in r0:
    R0 = 3 - s
    jnum = d + g - u - l
    if jnum % 5 or jnum < 0:
        print('   ', (u, g, s, l, t, d), 'j not a nonnegative integer -> no SL(5) scalar'); continue
    j = jnum // 5
    need = j * (5 - R0) + max(0, l - R0)
    print('   ', (u, g, s, l, t, d), 'R0=%d j=%d needed one-form polarizations=%d > g=%d : %s' % (R0, j, need, g, need > g))
    ok &= need > g
print('all admissible r=0 rows excluded:', ok)
print('positive-r rows have d > g (positive Tor excluded):', all(x[6] > x[1] for x in rows if x[5] > 0))
