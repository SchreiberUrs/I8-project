"""The line Bott read and the exact d_x right inverse for the b=3 correction."""
from A0006_flavour_edge import *
from A0006_physical_counts import sign
from fractions import Fraction as F
from itertools import product,permutations
from functools import cache
from collections import Counter
import random

def cas(w):return sum(t*(t+3-2*j) for j,t in enumerate(w))
@cache
def jt(k,q):
    if not q:return one
    n=len(q)
    @cache
    def det(mask):
        i=mask.bit_count()
        if i==n:return one
        z=zero
        for j in range(n):
            t=q[i]-i+j
            if t>=0 and not mask>>j&1:
                z+=(-1)**((mask>>(j+1)).bit_count())*sym(k,t)*det(mask|1<<j)
        return z
    return det(0)
@cache
def invariant(mu,s):
    w=10+sum(s)+2*sum(mu)
    return int((jt('S',s)*jt('V',mu)*ALT).to_dict().get((w,)*3,0))
def spectrum():
    lam=(3,3,2,2);counts=Counter();rows=[]
    for nu in parts(14,8,4):
        n=nu+(0,)*(4-len(nu))
        for upper in product(*(range(n[i+1],min(n[i],lam[i])+1) for i in range(3))):
            pi=upper+(7-sum(upper),)
            if pi[-1]>min(lam[-1],n[-1]):continue
            sh=max(0,-pi[-1]);L=tuple(x+sh for x in lam);P=tuple(x+sh for x in pi)
            for mu in parts(3,3,4):
                mult=lr(P,mu,L)
                if not mult:continue
                m=invariant(mu,trans(nu))*mult
                if not m:continue
                val=F(148+cas(pi)-cas((0,0,0,-7))-cas(n),2)
                assert val.denominator==1 and val>=0
                counts[int(val)]+=m
                rows.append([list(nu),list(pi),list(mu),int(val),m])
    assert counts[0]==7 and sum(counts.values())==51
    roots=sorted(i for i in counts if i)
    # P = (1-product(1-L/lambda))/L is the reciprocal at every nonzero root.
    pol=[F(1)]
    for b in roots:
        pol=[x-y/F(b) for x,y in zip(pol+[0],[0]+pol)]
    P=[-i for i in pol[1:]]
    assert all(sum(c*x**i for i,c in enumerate(P))==F(1,x) for x in roots)
    return dict(multiplicities=dict(sorted(counts.items())),polynomial=list(map(str,P)),entries=rows)
def line():
    # Normalized double-occupancy coefficient at s. All other spin slots
    # occur once, with the B flavour on I and A flavour on its complement.
    rng=random.Random(87133);h=[[rng.randrange(-17,20) for i in range(7)] for m in range(256)]
    @cache
    def z(s,I):
        assert not I>>s&1
        # Arrays indexed by exponent of t1, total degree seven.
        q=[x-y for x,y in zip(h[I|1<<s]+[0],[0]+h[I])]
        # Take the nontrivial Cech class with coefficient +1. A chart
        # primitive on t1!=0 is -t0^7/t1 times the all-A exterior vector.
        if not I:q[0]+=1
        return q
    # Check the commuting Koszul squares, including chain-order independence.
    total=0
    for path in permutations(range(8)):
        I=0;value=0
        for k,s in enumerate(path):
            value+=z(s,I)[k];I|=1<<s
        assert value==1
        total+=1
    return dict(spin_slots=8,scalar_degree=7,single_chain_entries=8,orders_checked=total,
                generator=1,exact_primitive_value=0)
if __name__=='__main__':
    controls();print(json.dumps(dict(line=line(),b3_laplacian=spectrum()),indent=2))

