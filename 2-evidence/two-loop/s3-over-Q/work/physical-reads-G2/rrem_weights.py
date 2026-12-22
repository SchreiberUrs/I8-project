"""FOLLOWUP-002 item 2: re-enumeration of the stage 8 §4 weight count (G2's own enumeration).
Inputs (reported, stage 8 §4): (engineering+ghost/2, diagonal-5ghost/2) weights
 mu (-1/2,-7/2), gamma (-1,-4), b (-3/2,-15/2); b-spectator (1/2,3/2); t (1/2,5/2); d_hol (1,1); Koszul var (1/2,7/2).
Target: action weight eight.  u,g,s = numbers of vector, one-form and scalar-support slots, n=u+g+s=4."""
from fractions import Fraction as F
from itertools import product
wt = {'u': (F(-1, 2), F(-7, 2)), 'g': (F(-1), F(-4)), 's': (F(-3, 2), F(-15, 2))}
sb, st, dh, kz = (F(1, 2), F(3, 2)), (F(1, 2), F(5, 2)), (F(1), F(1)), (F(1, 2), F(7, 2))
# derive the target weights from the stage-8 statements, not assume them: engineering 8, and diagonal D
# chosen so that r=0 reproduces l+2t=4+3s (checked below for consistency on all (u,g,s))
def weights(u, g, s, l, t, r, d):
    E = u*wt['u'][0] + g*wt['g'][0] + s*wt['s'][0] + l*sb[0] + t*st[0] + d*dh[0] + r*kz[0]
    D = u*wt['u'][1] + g*wt['g'][1] + s*wt['s'][1] + l*sb[1] + t*st[1] + d*dh[1] + r*kz[1]
    return E, D
rows = []; dviol = []
for u, g, s in product(range(5), repeat=3):
    if u+g+s != 4: continue
    for l, t, r in product(range(6), range(2), range(6)):
        d = 8 + F(u, 2) + g + F(3*s, 2) - F(l+t+r, 2)
        if d.denominator != 1 or d < 0: continue
        E, D = weights(u, g, s, l, t, r, d)
        assert E == 8
        if D != 0: continue
        if r > 0 and not d > g: dviol.append((u, g, s, l, t, r, d))
        if r == 0: rows.append((u, g, s, l, t, int(d)))
print('positive-r multidegrees with d <= g (would allow Tor/origin terms):', dviol)
print('r=0 admissible rows (u,g,s,l,t,d):', rows, ' count', len(rows))
ok = True
for (u, g, s, l, t, d) in rows:
    assert l + 2*t == 4 + 3*s
    R0 = 3 - s
    jj = F(d + g - u - l, 5)
    cond = (jj.denominator == 1 and jj >= 0)
    lhs = jj*(5 - R0) + max(0, l - R0)
    print('  row', (u, g, s, l, t, d), ' j =', jj, ' j(5-R0)+max(0,l-R0) =', lhs, ' > g =', g, ':', lhs > g, ' (j integral>=0:', cond, ')')
    ok &= (not cond) or lhs > g
print('all admissible rows excluded:', ok)
