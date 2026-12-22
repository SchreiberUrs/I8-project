import sys, random
sys.path.insert(0,'/home/claude/audit/release')
import release_quintic as RQ
from step8_checks import det, dot, four_vector
from fractions import Fraction
R = random.Random(11)
def pt():
    hs = [[R.randint(-4,4) for _ in range(5)] for _ in range(4)]
    h0 = [-sum(h[k] for h in hs) for k in range(5)]
    xs = []
    for h in hs:
        v = [R.randint(-4,4) for _ in range(5)]
        hv = dot(h,v); h2 = dot(h,h); xs.append([h2*a - hv*b for a,b in zip(v,h)])
    a = [R.randint(-4,4) for _ in range(5)]
    return h0, a, hs, xs
ratios = set(); ratios_fv = set(); n = 0
for t in range(40):
    h0, a, hs, xs = pt()
    c4 = det([a] + hs) * det([[dot(hs[i], xs[j]) for j in range(4)] for i in range(4)])
    o = RQ.open_at((1,2,3,4), [tuple(h0)] + [tuple(h) for h in hs], [tuple(a)] + [tuple(x) for x in xs], {1,2,3,4}, False)
    rel = sum(Fraction(u)*v for u,v in zip(o, a))
    _, fv = four_vector(list(zip([tuple(h) for h in hs], [tuple(x) for x in xs])))
    relfv = dot(fv, a)
    if c4 != 0:
        ratios.add(Fraction(rel, 1) / c4); ratios_fv.add(Fraction(relfv, c4)); n += 1
print('points', n, 'open_at/c4 ratios', ratios, ' four_vector/c4 ratios', ratios_fv)
