"""Exact exterior-algebra coordinates for the 256 physical states on a light-cone screen."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import passive_flux as pf
B,ct,s,r=pf.B,pf.ct,pf.s,pf.r
CRE=(0,1,2,4,8,3,5,9)
ANN=tuple(15^m for m in CRE)
PIN="6ce1db308164ad79ac016f10036dc72d69a69fecea6d799c532921f173a1f635"


def sign(i,j):
    return (-1)**sum((j%bit).bit_count() for bit in bits(i))


def bits(mask):
    while mask:
        x=mask&-mask
        yield x
        mask^=x


def wedge(A,B):
    out={}
    for i,a in A.items():
        for j,b in B.items():
            if i&j: continue
            m=i|j; out[m]=out.get(m,0)+a*b*sign(i,j)
    return r.clean(out)


@lru_cache(maxsize=None)
def state(mask):
    if not mask: return {14:Q(1)}
    bit=mask&-mask; other=mask^bit
    return pf.charge(state(other),other.bit_count()%2,{CRE[bit.bit_length()-1]:1},1)


@lru_cache(maxsize=None)
def pivots(odd):
    table={}
    for m in range(256):
        if m.bit_count()%2!=odd: continue
        z=state(m).copy(); coeff={m:Q(1)}
        while z:
            i=min(z); c=z[i]
            if i not in table:
                table[i]=s.add((1/c,z)),s.add((1/c,coeff))
                break
            v,w=table[i]
            z=s.add((1,z),(-c,v))
            coeff=s.add((1,coeff),(-c,w))
        assert z
    assert len(table)==128
    return table


def coordinates(z,odd,k):
    z=z.copy(); coeff={}
    piv=pivots(int(odd))
    while z:
        j=min(z); c=z[j]; v,w=piv[j]
        z=s.add((1,z),(-c,v)); coeff=s.add((1,coeff),(c,w))
    return {m:a/Q(k)**((m.bit_count()+1)//2) for m,a in coeff.items()}


def to_state(coeff,k):
    return s.add(*((a*Q(k)**((m.bit_count()+1)//2),state(m)) for m,a in coeff.items()))


@lru_cache(maxsize=None)
def norms():
    vals=[]
    for i,m in enumerate(ANN):
        assert not pf.charge(state(0),False,{m:1},1)
        z=pf.charge(state(1<<i),True,{m:1},1)
        x=z.get(14,0); assert x and z==s.add((x,state(0)))
        vals.append(x)
    return vals


def act(z,eps,k):
    ans={}
    for c,h in eps.items():
        if c in CRE:
            i=CRE.index(c); term=wedge({1<<i:h},z)
        else:
            i=ANN.index(c); bit=1<<i
            term={m^bit:a*sign(bit,m^bit)*k*norms()[i]*h for m,a in z.items() if m&bit}
        ans=s.add((1,ans),(1,term))
    return ans


if __name__=="__main__":
    assert sha256((pf.HERE/"passive_flux.py").read_bytes()).hexdigest()==PIN
    print("kinematical charge pairings at unit p+",norms(),flush=True)
    for j in range(256):
        for m in range(16):
            Y=pf.charge(state(j),j.bit_count()%2,{m:1},1)
            Z=act({j:1},{m:1},1)
            assert Y==to_state(Z,1),(j,m)
        assert coordinates(to_state({j:1},-3),j.bit_count()%2,-3)=={j:1}
    print("256 state conversions and all 4096 supercharge columns verified",flush=True)

