"""Direct two-wave spin heat and a physical transverse gravitino curvature block."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import oriented_symbols as cliff
from two_wave_jump import scalar_weight

HERE=Path(__file__).resolve().parent
INPUTS={"oriented_symbols.py":"2a9b3eaa5fb14c019d2ef878f1bdc3e9ea10902d15e00b518d8fff95ab46fdee",
        "two_wave_jump.py":"52d5d28819c0016bad9105b11a76547f62e4f6003c6ac5aa56883c8c140b80f7"}
zero=(0,0,0,0)
units=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def shift(mask):
    return (int(bool(mask&1))-int(bool(mask&2)),int(bool(mask&1))+int(bool(mask&2)),0,0)


def dirac(mark,done):
    # One rescaled first-order, volume-conjugated geometric Dirac operator.
    # marks 1,2: one fibre warp. mark 3: base conformal term and sigma^2/2.
    H=shift(done)
    out=[]
    if mark in (1,2):
        return [(0,units[2],4,-1),(0,units[3],8,1)]
    for i in range(4):
        out.append((0,units[i],1<<i,1))
        val=H[i]+(shift(3)[i]//2 if mark==3 else 0)
        if val:
            out.append((1,zero,1<<i,val))
    return out


@lru_cache(maxsize=None)
def step(mark,done):
    H=shift(done)
    if not mark:
        out=[(1,units[i],0,-2*v*cliff.signature[i]) for i,v in enumerate(H) if v]
        inside=sum(x*x*s for x,s in zip(H,cliff.signature))
        return tuple(out+([(2,zero,0,-inside)] if inside else []))
    coeff=defaultdict(int)
    for right in range(4):
        if right&mark!=right:
            continue
        left=mark^right
        for a,u,b,c in dirac(left,done|right):
            for f,v,g,i in dirac(right,done):
                coeff[a+f,plus(u,v),b^g]-=c*i*cliff.blade_sign(b,g)
    return tuple((*key,c) for key,c in coeff.items() if c)


@lru_cache(maxsize=None)
def gaussian(power):
    if any(n%2 for n in power):
        return 0
    return prod(Q(factorial(n),4**(n//2)*factorial(n//2))*s**(n//2)
                for s,n in zip(cliff.signature,power))


def direct(m):
    limit=2*m
    cur={(0,0,zero,0):1}
    result=[defaultdict(Q) for _ in range(m+1)]
    for n in range(limit+3):
        nxt=defaultdict(int)
        for (mask,t,u,b),val in cur.items():
            if mask==3 and t%2==0:
                result[t//2][b]+=Q(val,factorial(n))*gaussian(u)
            for mark in range(4):
                if mask&mark:
                    continue
                for d,v,g,c in step(mark,mask):
                    if t+d<=limit:
                        nxt[mask|mark,t+d,plus(u,v),b^g]+=val*c*cliff.blade_sign(g,b)
        cur={k:v for k,v in nxt.items() if v}
    assert not cur
    result[0][0]+=2
    return [{b:v for b,v in d.items() if v} for d in result]


def weight(m):
    if m<1:
        return Q(0)
    return -Q((m-1)*factorial(m-1)*(6*m+2),factorial(2*m+2))


def main():
    for name,h in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    res=direct(6)
    for m,ans in enumerate(res):
        val=(-4)**m*weight(m)
        assert ans==({0:val} if val else {}),(m,ans,val)
    assert weight(2)/scalar_weight(2)==-Q(7,8)
    assert weight(5)==-Q(1,155925)
    assert weight(6)/scalar_weight(6)==-Q(19,72)
    print("spin weights",weight(5),weight(6),"curvature-block c/S^6",weight(6))
    print("checked matrix-valued heat through a12",res)


if __name__=="__main__":
    main()
