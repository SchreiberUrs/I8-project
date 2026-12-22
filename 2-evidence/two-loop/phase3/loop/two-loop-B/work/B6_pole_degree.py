"""Certify zero ordered pole coefficients from ordinary total orders of their four flavour minors."""
from B6_Q_pole import J,X,wordminors,triplets,star,cut,FLAGS,XI,np,AB,W,sys
from B6_gx_pole import probes
from B6_exact_pull import af
from B6_Q_order import R
from B6_ordered_jet import delta,pre as cumulative
from contextlib import contextmanager
from itertools import combinations,product
from math import prod
@contextmanager
def total(e):
    save=(R.coords,R.pairs,J.setring,cut.F,R.D)
    def setring(shape):
        cap=J.shape_=(e,)*4;coords=tuple(k for k in product(range(e+1),repeat=4) if sum(k)<=e);ix={q:i for i,q in enumerate(coords)}
        dots=tuple(tuple((ix[a],ix[tuple(x-y for x,y in zip(k,a))]) for a in product(*(range(x+1) for x in k))) for k in coords)
        R.D=cap;J.coords=coords;J.dots=dots;J.N=len(coords);J.unit=np.zeros(J.N,dtype=object);J.unit[0]=1
        R.coords=lambda _:coords;R.pairs=lambda _:dots
    J.setring=setring;cut.F=J
    try:yield
    finally:R.coords,R.pairs,J.setring,cut.F,R.D=save
def orders(j,i,theta,fi,direct,K=(1,3,3,2),degree=2,order0=(3,6,4,5)):
    with total(degree):
        L,R,rf,pre,s=cut.frame(j,i,4,theta,XI,FLAGS[fi],direct)
        words,ps,tabs=probes(j);Z,dw,fac=wordminors(j,i,rf,s,words,2)
        V,dz=triplets(L,R);trips=list(combinations(range(6),3))
        n=np.array([sum(k) for k in J.coords],dtype=np.int64)
        def ordv(x):return int(np.min(np.where(np.asarray(J.const(x).v,dtype=object)!=0,n,degree+1)))
        xmin=ordv(pre)+4*ordv(fac)
        mass={(a,b):J.const(cut.mass(L[:,2*a:2*a+2],L[:,2*b:2*b+2])) for a,b in combinations(range(6),2)}
        old=[i]+[a for a in range(7) if a not in (i,j)]
        out={}
        for g,A in enumerate(trips[:10]):
            B=tuple(k for k in range(6) if k not in A);sides=[[mass[q] for q in combinations(T,2)] for T in (A,B)]
            m=sum(sides[0]);assert m==sum(sides[1])
            md=ordv(m);assert md<=degree
            # m has monomial initial form in the iterated chart whose total
            # degree equals its ordinary order. Check the independent support
            # count from the original 7 labels before the marked cut.
            ns=sum(old[k]>=3 for k in A);expected=2 if ns in (0,3) else 1
            assert md==expected,(j,i,A,md,expected)
            order=[k for k in order0 if k!=j];local=[k for k in range(3,7) if k!=j]
            dd=delta(A,old,order);pivot=(0,*[dd[order.index(k)] for k in local])
            assert m.v[J.coords.index(pivot)] and sum(pivot)==md
            D=(0,*cumulative(dd))
            for c,vv in zip(J.coords,m.v):
                if vv:assert all(x>=y for x,y in zip(cumulative((c[0],*[c[1+local.index(k)] for k in order])),D))
            lower=[]
            for side in sides:
                v=[ordv(x) for x in side]
                lower.extend([sum(v),md+min(x+y for x,y in combinations(v,2))])
            base=xmin+min(lower)
            bnd=[1000]*4
            for u in (g,trips.index(B)):
                v=V[:,u]
                for t in (v,star(v)):
                    zz=X.mul(Z,t[:,None,:]).sum(axis=2)
                    mn=np.min(np.where(zz!=0,n[:,None],degree+1),axis=0)
                    pr=mn[ps[0]]+mn[ps[1]]
                    for r,tt in enumerate(tabs):
                        if tt:bnd[r]=min(bnd[r],base+min(int(pr[a]+pr[b]) for a,b,c in tt))
            s0=sum(3-K[a-3]+3*int(a==i) for a in range(3,7) if a!=j)
            cap=[1+r%2+s0+md for r in range(4)]
            out[str(A)]=(bnd,cap)
        return out
if __name__=='__main__':
    j,i,th=map(int,sys.argv[1:4]);d=af.shortlist(j,th,0);g=orders(j,i,th,0,d)
    print(sum(x<=y for a,b in g.values() for x,y in zip(a,b)),'possible',g)


