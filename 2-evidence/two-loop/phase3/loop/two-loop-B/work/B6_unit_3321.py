"""Real octonion duals in the common unit Fock frame; low occupation, high holes."""
from B6_compact_3321 import seeds,swap,plus,gram
from A0010_3210_row import sgn
from collections import Counter
from functools import cache
import json
HI=((1<<32)-1)^255
@cache
def lift(k):
    # Real low vector uses the dual of the real-to-complex high-hole
    # convention; conjugate matrices preserve the diagonal evaluation.
    z=[(0,0,1)]
    for i in range(32):
        if not (k>>i)&1:continue
        u=i&~1;phase=((1 if i>=8 else -1)*(i&1))%4
        sign=(1,1,1,-1)[(i%8)//2] if i&1 else 1
        z=[(m|(1<<j),(p+phase)%4,v*sgn(m,1<<j)*sign*(-1 if i&1 and j&1 else 1))
           for m,p,v in z for j in (u,u+1) if not m>>j&1]
    return z
def unit(d):
    out=[Counter(),Counter()]
    for occ,c in d.items():
        k=HI^occ;low=k&255;h=k>>8
        assert low.bit_count()==h.bit_count()
        # Hodge star in each high slot (all original tops are even).
        for j in range(3):
            u=(h>>(j*8))&255;c*=sgn(u,255^u)
        den=1<<low.bit_count()
        for outk,p,v in lift(k):
            hi=outk>>8;s=c*v*(1 if p<2 else -1)
            for j in range(3):
                u=(hi>>(j*8))&255;s*=sgn(u,255^u)
            out[p%2][HI^outk]+=s*4//den
    assert not any(out[1].values()) and all(v%4==0 for v in out[0].values())
    return {k:v//4 for k,v in out[0].items() if v}
def get():
    base=seeds();even=[plus(z,swap(z)) for z in base];a,b,c=[even[i] for i in (0,1,4)]
    def linear(i,x):return plus({k:i*v for k,v in a.items()},x)
    real=[linear(-2,b),linear(-6,c)];ch=[unit(z) for z in real]
    assert gram(real)==gram(ch)
    return ch
if __name__=='__main__':print(json.dumps([{n:sum((k&255).bit_count()==n for k in z) for n in (0,1,2)} for z in get()]))

