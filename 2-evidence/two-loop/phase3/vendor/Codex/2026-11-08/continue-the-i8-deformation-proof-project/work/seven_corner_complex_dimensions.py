"""Invariant sizes of the five-term global-section complex in the (5,5,1,1) corner."""
from functools import cache
from math import factorial
import json,numpy as np
import five_character_fast as F
B=F.B;N=28
def strip(t):return tuple(x for x in t if x)
def outer(mu):
    g=[5+(mu[i] if i<len(mu) else 0) for i in range(4)]
    return strip(tuple(g)+(2,0,0))
@cache
def vector(lam):
    x=lam+(0,)*(7-len(lam));out=[]
    for i in range(7):
        for d in (-1,1):
            y=[*x];y[i]+=d
            if min(y)>=0 and all(a>=b for a,b in zip(y,y[1:])):out.append(strip(tuple(y)))
    return out
def run():
    F.N=N;F.parts=[t for n in range(0,N+1,2) for t in B.types(n)];F.index={t:i for i,t in enumerate(F.parts)}
    F.degrees=np.array(list(map(sum,F.parts)));F.leg.cache_clear();F.cycle.cache_clear();F.blocks=F.make_splits()
    cs=list(B.types(7));vals=np.array([F.cycle(c) for c in cs],dtype=object)
    @cache
    def dims(lam):
        n=sum(lam);idx=np.flatnonzero(F.degrees==n);den=factorial(n)
        ch=np.array([B.sym_char(lam,F.parts[i])*(den//B.z(F.parts[i])) for i in idx],dtype=object)
        tmp=vals[:,idx]@ch;assert all(x%den==0 for x in tmp)
        return np.array([int(v//den) for v in tmp],dtype=object)
    def inv(lam,coeff):
        v=sum(5040//B.z(c)*x*y for c,x,y in zip(cs,dims(lam),coeff));assert v%5040==0
        return int(v//5040)
    I=[1]*len(cs);std=[c.count(1)-1 for c in cs];s2=[(u*u+c.count(1)+2*c.count(2)-1)//2 for c,u in zip(cs,std)]
    e2=[(u*u-c.count(1)-2*c.count(2)+1)//2 for c,u in zip(cs,std)]
    data={}
    # Degree 0 and 1 incidence terms of the two commuting differentials.
    data['H2_wedgeA']=inv(outer((2,2,1,1)),I)
    data['H1_HtensorA']=[inv(outer(x),std) for x in ((2,1,1),(1,1,1,1))]
    data['H0_SymH']=[inv(outer((2,)),s2),inv(outer((1,1)),e2)]
    data['H0_WtensorA']=sum(inv(l,I) for l in vector(outer((1,1,1))))
    data['H-1_WtensorH']=sum(inv(l,std) for l in vector(outer((1,))))
    data['weights']={z:outer(k) for z,k in [('A',(1,1,1)),('HA',(2,1,1)),('S2H',(2,)),('wedgeA',(2,2,1,1))]}
    (F.B.root/'seven-corner-complex-dimensions.json').write_text(json.dumps(data));print(data,flush=True)
if __name__=='__main__':run()
