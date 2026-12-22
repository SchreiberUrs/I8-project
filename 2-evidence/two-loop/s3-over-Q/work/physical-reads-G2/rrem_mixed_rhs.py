"""FOLLOWUP-003: right side R = I1 l2(u,Y) - D(h+p) I2(u,Y) of stage-8 eq. (2) for a metric packet u=(x,h) and Y(p).
Primitives: im.include, im.differential.  Target l2 as stated in stage 8 §2 (reported)."""
from fractions import Fraction as F
import g2common as g
import insertion_map as im

def Ylift(p):
    terms = [(1, im.include('g', p, {4: 1}, 48))]
    for j in range(4):
        c = 4*(-1)**(j+1)*p.get(j, 0)
        if c: terms.append((c, im.include('m', p, {4: 1}, 15 ^ (1 << j))))
    terms.append((F(-1, 2), im.include('n', p, 1, 0)))
    out = {}
    for c, st in terms:
        for k, v in st.items(): out[k] = out.get(k, 0) + c*v
    return {k: v for k, v in out.items() if v}

def addp(a, b): 
    s = {k: a.get(k, 0) + b.get(k, 0) for k in set(a) | set(b)}; return {k: v for k, v in s.items() if v}

def rhs(ix, h, p):
    xp = p.get(ix, 0)                         # x = f_{ix+1}: x.p = p component along e_{ix+1}
    hp = addp(h, p)
    m1 = (1 << ix) | (1 << 4) | (1 << 5)      # theta(x) ^ b5 ^ t  (ix<4: already increasing)
    L = {}
    for c, st in ((1, im.include('g', hp, {4: xp}, m1)), (1, im.include('m', hp, {4: -4*xp*xp}, 15))):
        for k, v in st.items(): L[k] = L.get(k, 0) + c*v
    I2 = {('H', (5+ix, 5+ix)): 1}             # x (x) x raised
    DI2 = im.differential(hp, I2)
    R = {k: L.get(k, 0) - DI2.get(k, 0) for k in set(L) | set(DI2)}
    return {k: v for k, v in R.items() if v}, L, DI2

if __name__ == '__main__':
    for ix, h, p in ((0, {1: 1}, {0: -1, 1: -1, 2: -1}), (1, {0: 1, 2: 1}, {1: -1, 3: -1}), (2, {0: 1, 1: 1}, {0: -1, 2: 2, 3: -1})):
        Iu = im.include('m', h, {ix: 1}, 1 << ix)
        R, L, DI2 = rhs(ix, h, p)
        print('packet x=f%d h=%s p=%s : I1u blocks %s; I1Y blocks %s' % (ix+1, h, p, sorted({k[0] for k in Iu}), sorted({k[0] for k in Ylift(p)})))
        print('   R blocks:', {b: sum(1 for k in R if k[0] == b) for b in sorted({k[0] for k in R})},
              ' (I1 l2 blocks', sorted({k[0] for k in L}), '; D I2 blocks', sorted({k[0] for k in DI2}), ')')
