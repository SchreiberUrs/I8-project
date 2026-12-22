"""A transposed trace row for a physical input in the (3,3,3,0) sector.
Order the low slot first (exterior x), then the three labelled high slots.
Compare the shear, positive Koszul homotopy and inverse shear to the closed
beta-integral coefficients. All arithmetic is over Q. No soft divisions.
"""
from fractions import Fraction as F
from math import comb,factorial
from itertools import product,combinations
from collections import Counter
from functools import cache
import json,random
N=8;TOP=255;FULL=(1<<24)-1
def side(x,y):return -1 if sum((y&((1<<i)-1)).bit_count() for i in range(24) if x>>i&1)%2 else 1
@cache
def times_A(bits,high):
    if not bits:return int(high==FULL)
    i=bits.bit_length()-1
    ans=0
    for slot in range(3):
        bit=1<<(slot*8+i)
        if not high&bit:ans+=side(bit,high)*times_A(bits^(1<<i),high|bit)
    return ans
def remove(x,i):return (-1 if (x&((1<<i)-1)).bit_count()%2 else 1,x^(1<<i))
def weight(h):return F(factorial(h-1)*factorial(8-h),factorial(8))
def fast(i,x,high):
    if not x>>i&1:return F(0)
    sig,r=remove(x,i)
    return weight(x.bit_count())*sig*times_A(r,high)
def shear(i,x,high):
    # x=y-A. Move the selected y symbols to the front, differentiate,
    # then set y=A, which is exactly undoing the shear and setting x=0.
    S=[j for j in range(8) if x>>j&1];out=F(0)
    for n in range(1,len(S)+1):
        for keep in combinations(S,n):
            ym=sum(1<<j for j in keep)
            if not ym>>i&1:continue
            am=x^ym;sg=side(ym,am)*(-1)**am.bit_count()
            z,left=remove(ym,i)
            out+=F(sg*z*side(left,am)*times_A(left|am,high),9-n)
    return out
def boundary(x,high):
    # Read q_total T for an arbitrary coefficient T=(x,high) at ghost zero.
    h=x.bit_count();ans=F(0)
    for i in range(8):
        s=1<<i
        if not x&s:ans+=side(s,x)*fast(i,x|s,high)
        for a in range(3):
            q=1<<(a*8+i)
            if not q&high:ans+=(-1)**h*side(q,high)*fast(i,x,high|q)
    return ans
def main():
    rng=random.Random(11731);co=Counter();bd=Counter();overlap=0
    for ds in product(range(3),repeat=3):
        d=sum(ds);h=1+d
        for trial in range(12):
            inds=rng.sample(range(8),h)
            i=inds[-1];x=sum(1<<n for n in inds);holes=0;at=0
            for slot,z in enumerate(ds):
                for j in inds[at:at+z]:holes|=1<<(8*slot+j)
                at+=z
            high=FULL^holes
            val=fast(i,x,high);assert val and shear(i,x,high)==val
            co[h]+=1
            for j in (rng.randrange(8),i):
                assert shear(j,x,high)==fast(j,x,high)
            T=x^(1<<i)
            if T:assert boundary(T,high)==0;bd[d]+=1
            else:assert boundary(T,high)==1
            if d>=2:
                # Repeated flavour in different high slots. Exterior
                # substitution kills an attempted repeated diagonal generator.
                shp=[j for j,z in enumerate(ds) if z]
                if len(shp)>1:
                    mask=holes;u0=next(j for j in range(8) if mask>>(8*shp[0]+j)&1)
                    u1=next(j for j in range(8) if mask>>(8*shp[1]+j)&1)
                    mask^=(1<<(8*shp[1]+u1))|(1<<(8*shp[1]+u0))
                    hh=FULL^mask
                    assert shear(i,x,hh)==fast(i,x,hh)==0;overlap+=1
    for h in range(1,8):assert (8-h)*weight(h+1)==h*weight(h)
    assert sum(fast(i,1<<i,FULL) for i in range(8))==1
    return dict(weights=[str(weight(h)) for h in range(1,8)],nonzero_shear_cases=dict(co),
                diagonal_overlap_zero=overlap,physical_boundary_cases=dict(bd),representative=1)
if __name__=='__main__':print(json.dumps(main(),indent=2))
