"""Full Einstein/Maxwell/CS perturbiner on the five bosonic marks of the mixed nine-particle product."""
from functools import cache
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from time import perf_counter
import json,sys
from A0022_mixed_sew import fixture
from A0021_fixture import eta,dual,dot
from A0013_angular_transfer import controls
from flint import fmpq,fmpq_mat
Z=fmpq(0);I=fmpq_mat(eta.tolist());FULL=(1<<11)-1
@cache
def subsets(s):return tuple(x for x in range(s+1) if not x&~s)
@cache
def indices(m):return tuple(i for i in range(11) if m>>i&1)
@cache
def signs(a,b):return (-1)**sum((b%(1<<i)).bit_count() for i in indices(a))
def plus(out,k,v):
    if v:
        a=out.get(k,0)+v
        if a:out[k]=a
        else:out.pop(k,None)
def accum(dst,v,k=1):
    for key,c in v.items():plus(dst,key,k*c)
def exterior(a,b):
    d={}
    for h,v in a.items():
        for g,w in b.items():
            if not h&g:plus(d,h|g,v*w*signs(h,g))
    return d
def dualform(A):
    d={}
    for m,v in A.items():
        a=[dual[i] for i in indices(m)];sg=(-1)**sum(i>j for k,i in enumerate(a) for j in a[k+1:])
        d[sum(1<<i for i in a)]=v*sg
    return d
def deriv(p,V):return exterior({1<<i:c for i,c in enumerate(p) if c},V)
def interior(A):
    s=[{} for i in range(11)]
    for m,v in A.items():
        for j,i in enumerate(indices(m)):s[i][m^(1<<i)]=(-1)**j*v
    return s
def contract(p,V):
    d={}
    for i,a in enumerate(interior(V)):
        if p[i]:accum(d,a,p[i])
    return d
def trace(M):return sum((M[i,i] for i in range(M.nrows())),Z)
def zero(a,b):return fmpq_mat(a,b)
def op(M):
    return [[(i,M[i,j]) for i in range(11) if M[i,j]] for j in range(11)]
def lith(g,V):
    o={}
    for m,v in V.items():
        for l,j in enumerate(indices(m)):
            r=m^(1<<j)
            for i,c in g[j]:
                if not r>>i&1:plus(o,r|(1<<i),(-1)**l*signs(1<<i,r)*v*c)
    return o

class Packet:
    def __init__(self,p,h,c):
        self.n=len(p);self.P=[tuple(map(int,eta@sum((p[i] for i in indices(m)),start=0*p[0]))) for m in range(1<<self.n)]
        self.h={};self.c={};self.F={};self.U={};self.G={};self.low={};self.V={0:fmpq(1)};self.inv={0:I};self.X={};self.T={};self.Y={};self.Hmix={}
        self.tr={};self.left={};self.right={};self.up={};self.fu={};self.ru={};self.lw={};self.rw={}
        self.ext_cache={};self.proper_mass={};self.diffs=[]
        for m in range(1,1<<self.n):
            controls();idx=indices(m);i=idx[0];w=len(idx)
            pm=self.P[m];mass=sum(pm[j]*pm[dual[j]] for j in range(11))
            self.h[m]=h.get(i,zero(11,11)) if w==1 else zero(11,11);self.c[m]=c.get(i,{}) if w==1 else {}
            self.refresh(m)
            A,J=self.source(m)
            if w>1:
                assert mass;self.proper_mass[m]=mass
                # Lowest unresolved coefficient obeys the flat contracted Bianchi and Lorenz identities.
                tr=trace(I*A);v=[sum(pm[dual[j]]*A[j,i] for j in range(11)) for i in range(11)]
                assert all(2*x==pm[i]*tr for i,x in enumerate(v)),('Einstein identity',m,v,tr)
                assert not contract(pm,J),('Maxwell identity',m)
                self.h[m]=2*A/mass;self.c[m]=dualform({k:-c/mass for k,c in J.items()})
                # Only this mask's values change. All lower masks are already solved.
                self.ext_cache.pop((m,0),None);self.refresh(m);A,J=self.source(m)
            assert not A and not J,('full residual',m,A,J)
    def refresh(self,m):
        p=self.P[m];h=self.h[m];U=self.inv
        U[m]=-I*sum((self.h[s]*U[m^s] for s in subsets(m) if s),start=zero(11,11))
        X=-sum((s.bit_count()*U[m^s]*self.h[s] for s in subsets(m) if s),start=zero(11,11))
        self.X[m]=op(X);self.Hmix[m]=X
        # Euler derivative log density is tr(I Dg)/2 = -tr(X)/2.
        self.V[m]=-sum((self.V[m^s]*trace(self.Hmix[s]) for s in subsets(m) if s),Z)/(2*m.bit_count())
        self.low[m]=fmpq_mat([[ (p[a]*h[t,b]+p[b]*h[t,a]-p[t]*h[a,b])/2 for a in range(11) for b in range(11)] for t in range(11)])
        G=self.G[m]=sum((U[m^s]*self.low[s] for s in subsets(m) if s),start=zero(11,121))
        tr=self.tr[m]=[sum((G[j,11*j+i] for j in range(11)),Z) for i in range(11)]
        self.left[m]=fmpq_mat([[G[j,11*i+k] for j in range(11) for k in range(11)] for i in range(11)])
        self.right[m]=fmpq_mat([[G[k,11*i+j] for i in range(11)] for j in range(11) for k in range(11)])
        self.F[m]=deriv(p,self.c[m]);self.lw[m]=interior(self.F[m])
        u={}
        for s in subsets(m):
            if s:accum(u,self.raise_one(s,m^s))
        self.up[m]=u;self.rw[m]=interior(u)
    def raise_one(self,e,b):
        key=e,b
        if key in self.ext_cache:return self.ext_cache[key]
        if not b:r=dualform(self.F[e])
        else:
            out={}
            for s in subsets(b):
                if s:accum(out,lith(self.X[s],self.raise_one(e,b^s)))
            r={j:v/b.bit_count() for j,v in out.items()}
        self.ext_cache[key]=r;return r
    def source(self,m):
        p=self.P[m];tt=self.tr[m];G=self.G[m]
        v=fmpq_mat([list(p)])*G;R=fmpq_mat(11,11,v.entries())-fmpq_mat(tt and [[u*w for w in p] for u in tt])
        for s in subsets(m):
            t=m^s
            if s and t:
                v=fmpq_mat([self.tr[s]])*self.G[t];R+=fmpq_mat(11,11,v.entries())-self.left[s]*self.right[t]
        assert R==R.transpose()
        mx=zero(11,11);ys=Z;dens={};cs={}
        for s in subsets(m):
            t=s^m
            if t:accum(dens,self.up[t],self.V[s])
            if not s or not t:continue
            F=self.F[s];U=self.up[t]
            if F and U:
                ys+=sum((v*U.get(j,0) for j,v in F.items()),Z)
                a,b=self.lw[s],self.rw[t]
                mx+=fmpq_mat([[sum((v*b[j].get(k,0) for k,v in u.items()),Z) for j in range(11)] for u in a])
            accum(cs,exterior(F,self.F[t]))
        self.T[m]=mx;self.Y[m]=ys
        stress=mx*I/2-I*ys/6
        for s in subsets(m):
            t=s^m
            if s and t:stress+=self.T[t]*self.h[s]/2-self.h[s]*self.Y[t]/6
        assert stress==stress.transpose()
        J=contract(p,dens)
        for k,u in cs.items():plus(J,FULL^k,signs(FULL^k,k)*u/2)
        return R-stress,J
    def value(self,m):return {k:str(v) for k,v in sorted(self.c[m].items())},[(j,str(v)) for j,v in enumerate(self.h[m].entries()) if v]
def build(rank,scale=1):
    p,h,_,_=fixture(rank)
    H={j+2:fmpq_mat((eta@v@eta).tolist()) for j,v in enumerate(h)}
    C={j:dualform({sum(1<<i for i in axes):fmpq(1)}) for j,axes in enumerate([(2,3,4),(7,8,9)])}
    return Packet([scale*v for v in p[:5]],H,C)
def main():
    controls();st=perf_counter();rows=[]
    for rank in (3,4):
        t=perf_counter();a=build(rank);b=build(rank,2);v=[];dig=sha256()
        for m in range(1,32):
            u,z=a.value(m);assert (u,z)==b.value(m);dig.update(str((m,u,z)).encode());v.append([m,len(u),len(z)])
        rows.append(dict(rank=rank,all_currents=v,full_five_mark_current=a.value(31),nonlinear_Einstein_Maxwell_checks=62,
            de_Donder_Lorenz_source_checks=52,scale_two_complete_identities=31,proper_squared_masses=a.proper_mass,
            coefficient_digest=dig.hexdigest(),seconds=perf_counter()-t))
    print(json.dumps(dict(cases=rows,seconds=perf_counter()-st,
        convention='Exterior Fourier symbol without i; lower-index metric with linear flat de Donder gauge, three-form in flat Lorenz gauge. Ric_ab=F_acde F_b^cde/12-g_ab F^2/144; div(sqrt(g)F^up)+epsilon F wedge F/2=0 for the chosen orientation. All tree components are included on every subset of the five bosonic marks of the mixed product.'),indent=2))
if __name__=='__main__':main()
