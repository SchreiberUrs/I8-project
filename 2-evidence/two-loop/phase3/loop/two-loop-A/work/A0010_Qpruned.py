"""Exact sparse support pruning in the Bose-orbit sum. Products of spatial
supports are Minkowski sums in the genuine rectangular Taylor ideal.
Only terms whose spatial degree can reach a nonzero tester are formed."""
from A0010_Qcontact import plans,arrays,V,cf
from functools import cache
from itertools import combinations,product
from math import prod
from flint import fmpq
class Supports:
    def __init__(self,K,tests):
        self.K=K
        self.combine=cache(self.combine)
        self.prepare=cache(self.prepare)
        self.scale=tuple(prod(2*c+1 for c in K.caps[i+1:]) for i in range(K.n))
        self.idx=lambda e:sum(int(v)*s for v,s in zip(e,self.scale))
        self.mask=sum(1<<self.idx(q) for q in product(*(range(c+1) for c in K.caps)))
        self.end=self.idx(K.caps)
        self.tests=[tuple({self.idx(k[:K.n]) for k in d}) for d in tests]
    def entries(self,u):
        while u:
            l=u&-u;yield l.bit_length()-1;u-=l
    def combine(self,x,y):
        if not x or not y:return 0
        if x.bit_count()>y.bit_count():return self.combine(y,x)
        a=0
        for i in self.entries(x):a|=y<<i
        return a&self.mask
    def prepare(self,which,left):
        # Store all candidate right degrees whose sum with a left degree
        # equals one of the test degrees, rejecting mixed-radix borrows.
        ans=0
        for d in self.tests[which]:
            for e in self.entries(left):
                if e<=d:ans|=1<<(d-e)
        return ans&self.mask
    def terms(self,p):
        return sum(1<<d for d in {self.idx(e[:self.K.n]) for e in p.monoms()})
def evalcut(K,L,B,tests):
    forms,masses=arrays(K,L,B);ids,orbits=plans();S=Supports(K,tests)
    M=V.C.ext[:,None]@V.J.K.JR@V.C.ext[None,:];M=M-M.transpose(1,0,2,3)
    odd={(i,j):sum((int(M[i,j,a,c])*K.y[a]*K.y[c] for a in range(4) for c in range(4)),K.zero) for i,j in combinations(range(6),2)}
    @cache
    def linear(n):return sum((x*y for x,y in zip(forms[n],K.y)),K.zero)
    @cache
    def ms(n):return S.terms(masses[n])
    @cache
    def fs(n):return S.terms(linear(n))
    @cache
    def may(b,w):
        s,t=w;v=1
        for i in s:
            v=S.combine(v,ms(i))
            if not v:return 0
        if b:
            for u in t:
                v=S.combine(v,fs(u))
                if not v:return 0
        return v
    @cache
    def pair(b,t):
        if not b:return K.one
        u,v=t
        if b==2:return K.mul(linear(u),linear(v))
        a,c=forms[u],forms[v]
        return sum((o*(K.mul(a[i],c[j])-K.mul(a[j],c[i])) for (i,j),o in odd.items() if o),K.zero)
    @cache
    def val(b,w):
        s,t=w
        return K.product([masses[i] for i in s]+[pair(b,t)])
    out=[fmpq(0)]*9;nonzero=[]
    for (b,idx),(cc,g) in orbits.items():
        D=tests[b]
        if not D:continue
        z=K.zero
        for aa,rr in g.items():
            possible=S.prepare(b,may(b,aa))
            if not possible:continue
            useful=[(w,n) for w,n in rr if possible&may(b,w)]
            if not useful:continue
            a=val(b,aa)
            if not a:continue
            y=sum((n*val(b,w) for w,n in useful),K.zero)
            if y:z+=K.mul(a,y)
        if z:
            d=sum((v*D.get(tuple(k),0) for k,v in z.terms()),fmpq(0))
            if d:
                nonzero.append([b,idx,str(d)])
                out=[x+d*cf(y) for x,y in zip(out,cc)]
    return out,nonzero

