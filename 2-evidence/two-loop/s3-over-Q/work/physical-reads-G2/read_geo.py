"""G2: is I(gamma=e3, mask 57) at h=e2 cohomologous to lambda * (H = e3 (x) e3)?  Solve
I - lambda H in im D(e2) by sparse elimination modulo primes, then rational reconstruction.
Primitive used: im.differential (component symbol D), im.include, im.basis.  Elimination is G2's."""
import sys, time
from fractions import Fraction as F
import g2common  # sets path
import insertion_map as im

t0 = time.time()
p = {1: 1}                                   # raised holomorphic momentum e2
keys = list(im.basis()) + [('K'+t, k) for t, k in im.basis()]
idx = {k: i for i, k in enumerate(keys)}
cols = []
for k in keys:
    col = im.differential(p, {k: 1})
    cols.append({idx[r]: v for r, v in col.items()})
print('built', len(cols), 'columns in %.1fs' % (time.time()-t0), flush=True)
I = im.include('g', {1: 1}, {2: 1}, 57)
Iv = {idx[r]: v for r, v in I.items()}
H = {idx[('H', (2, 2))]: 1}
DI = im.differential(p, I); DH = im.differential(p, {('H', (2, 2)): 1})
print('D I == 0:', not DI, '  D H == 0:', not DH, '  |I| =', len(Iv), ' blocks', sorted({k[0] for k in I}))
print('H/C projection of I:', {k: v for k, v in I.items() if k[0] in ('H', 'C')})

def reduce_mod(P):
    piv = {}                                   # pivot row -> reduced column (dict), normalized pivot 1
    def red(v):
        v = {r: x % P for r, x in v.items() if x % P}
        while v:
            r = max(v)
            if r not in piv: return v, r
            c = v[r]; pc = piv[r]
            for rr, x in pc.items():
                nv = (v.get(rr, 0) - c*x) % P
                if nv: v[rr] = nv
                else: v.pop(rr, None)
        return v, None
    for col in cols:
        cv = {r: (x.numerator * pow(x.denominator, -1, P)) % P if isinstance(x, F) else x % P for r, x in col.items()}
        v, r = red(cv)
        if r is not None:
            inv = pow(v[r], -1, P)
            piv[r] = {rr: (x*inv) % P for rr, x in v.items()}
    def tomod(vec):
        return {r: (x.numerator * pow(x.denominator, -1, P)) % P if isinstance(x, F) else x % P for r, x in vec.items()}
    rI, _ = red(tomod(Iv)); rH, _ = red(tomod(H))
    return len(piv), rI, rH

def ratrec(a, P):
    # rational reconstruction
    r0, r1, s0, s1 = P, a, 0, 1
    while r1*r1*2 > P:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q*r1, s1, s0 - q*s1
    return F(r1, s1)

for P in (2147483647, 1000000007):
    rank, rI, rH = reduce_mod(P)
    if not rH:
        print('P', P, 'H is exact mod P!'); continue
    # find lam with rI = lam rH
    r = max(rH); lam = (rI.get(r, 0) * pow(rH[r], -1, P)) % P
    resid = {k: (rI.get(k, 0) - lam*rH.get(k, 0)) % P for k in set(rI) | set(rH)}
    resid = {k: v for k, v in resid.items() if v}
    print('P', P, 'rank D =', rank, ' lambda mod P ->', ratrec(lam, P), ' residual empty:', not resid, ' (%.1fs)' % (time.time()-t0), flush=True)
