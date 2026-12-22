"""Integer, degree-homogeneous Bose-orbit contraction over Q.

A common denominator is cleared on each input family after the genuine
spacetime jets have been constructed. A Bose orbit has one multidegree,
so the entire computation within an orbit is over Z, with one rational
rescaling of the nine-column functional at the end.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd,lcm,prod
from types import FunctionType
from A0010_Qgeom import Ring
from flint import fmpz,fmpz_mpoly_ctx
from A0010_Qcontact import arrays,plans
import A0010_Qpruned as reference

class Integers(Ring):
    def __init__(self,K):
        self.shape,self.active,self.n,self.caps=K.shape,K.active,K.n,K.caps
        self.ctx=fmpz_mpoly_ctx.get(K.ctx.names())
        self.g=self.ctx.gens();self.y=self.g[self.n:]
        self.zero,self.one=self.ctx.constant(0),self.ctx.constant(1)
        self.kill=[x**(c+1) for x,c in zip(self.g,self.caps)]

def degree(b,a,c):
    h=Counter()
    for s,t in (a,c):
        h['s']+=len(s)
        if b:h.update(n for n,_ in t)
    return tuple(sorted(h.items()))

@cache
def degrees():
    ans={}
    for (b,k),(co,groups) in plans()[1].items():
        ds={degree(b,a,c) for a,rr in groups.items() for c,_ in rr}
        assert len(ds)==1,(b,k,ds)
        ans[b,k]=ds.pop()
    return ans

def integral(K,forms,masses):
    by_grade={}
    def include(name,p):
        for e,x in p.terms():
            k=name,sum(e[:K.n]);by_grade[k]=lcm(by_grade.get(k,1),int(x.q))
    for (name,i),vec in forms.items():
        for p in vec:include(name,p)
    for p in masses.values():include('s',p)
    denominators={name:by_grade.get((name,0),1) for name in ['s',*(k[0] for k in forms)]}
    power=Counter()
    for (name,grade),d in by_grade.items():
        if not grade:continue
        remaining=d//gcd(d,denominators[name])
        for prime,n in fmpz(remaining).factor():
            power[int(prime)]=max(power[int(prime)],(int(n)+grade-1)//grade)
    spatial=prod(p**n for p,n in power.items())
    scales=[spatial**i for i in range(sum(K.caps)+1)]
    assert all(denominators[name]*scales[grade]%d==0 for (name,grade),d in by_grade.items())
    def convert(name,p):
        d=denominators[name]
        return K.ctx.from_dict({e:int(x.p)*(d*scales[sum(e[:K.n])]//int(x.q)) for e,x in p.terms()})
    f={k:[convert(k[0],p) for p in vec] for k,vec in forms.items()}
    m={k:convert('s',p) for k,p in masses.items()}
    return f,m,denominators,scales

def evalcut(K,L,B,tests):
    Z=Integers(K)
    f,m,ds,scales=integral(Z,*arrays(K,L,B))
    weights=[{e:v/scales[sum(e[:K.n])] for e,v in row.items()} for row in tests]
    ids,orbits=plans()
    normalized={}
    for k,(cols,g) in orbits.items():
        scale=prod(ds[name]**power for name,power in degrees()[k])
        normalized[k]=[c/Fraction(scale) for c in cols],g
    # Keep exactly the independently checked support tests, odd symplectic
    # contractions and integer Bose multiplicities of the original engine.
    ns=dict(reference.evalcut.__globals__,arrays=lambda *args:(f,m),plans=lambda:(ids,normalized))
    run=FunctionType(reference.evalcut.__code__,ns)
    return run(Z,L,B,weights)

if __name__=='__main__':
    import sys,json
    import A0010_Qcompact as C
    C.init();C.controls()
    C.evalcut=evalcut
    j,th,i,fi=map(int,sys.argv[1:])
    global_fields=C.one(j,i,th,fi,C.shortlist(j,th,fi))
    print(json.dumps(global_fields))
