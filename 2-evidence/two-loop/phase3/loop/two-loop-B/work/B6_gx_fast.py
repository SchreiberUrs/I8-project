"""Apply A's simultaneous ordered-ideal quotient to the four compact 3321 channels."""
from B6_gx_pole import F,P,K,XI,FLAGS,frame,AB,star,mass,probes,on_words,minors_by_degree
from A0010_volumes import exterior
from itertools import combinations
from functools import cache
from contextlib import contextmanager
import A0010_ordered as O
import A0010_native as N
import numpy as np
@cache
def tables():
    i4={w:i for i,w in enumerate(combinations(range(12),4))};i2={w:i for i,w in enumerate(combinations(range(12),2))}
    labs=[[2*h+a for h in s for a in (0,1)] for s in combinations(range(6),3)]
    v=[]
    for a,b in combinations(range(6),2):
        c=[k for k in range(6) if k not in (a,b)]
        v.append((np.array([i4[tuple(q[k] for k in c)] for q in labs]),np.array([i2[q[a],q[b]] for q in labs]),(-1)**(a+b-1)))
    return v
def triplets(L,R):
    x=exterior(F.pack(L)[:,None])[:,0];y=exterior(F.pack(R)[:,np.array(AB),:])
    return sum(s*F.mul(x[:,i,None],y[:,:,j].transpose(0,2,1)) for i,j,s in tables())%P
def compute(j,i,theta,flag,direct,order0=(3,6,4,5)):
    order=[v for v in order0 if v!=j];local=[v for v in range(3,7) if v!=j]
    orderidx=[0]+[1+local.index(v) for v in order]
    cc=None
    with O.Ordered():
        def ring(shape):
            nonlocal cc
            O.setregion(tuple(shape[k] for k in orderidx))
            cc=F.coords;inv=[orderidx.index(k) for k in range(4)]
            F.coords=[tuple(q[k] for k in inv) for q in cc]
            F.shape_=tuple(max(q[k] for q in F.coords) for k in range(4))
        def multiply(x,y):
            if x.ndim==y.ndim==1:
                a,b=np.flatnonzero(x),np.flatnonzero(y)
                if len(a)>len(b):x,y,a=y,x,b
                if len(a)<=12:
                    z=np.zeros(F.N,np.int64)
                    for k in a:
                        u,v=O.shifted(O.caps,cc[k]);z[u]+=x[k]*y[v]
                    return z%P
            return N.dense(x,y)
        F.setring=ring;F.mul=multiply
        L,R,rf,pre,s=frame(j,i,4,theta,XI,FLAGS[flag],direct)
        z=triplets(L,R);trips=list(combinations(range(6),3));words,ps,tabs=probes(j)
        Z=minors_by_degree(j,i,rf,s,words,2);T=[]
        for k in range(20):
            v=z[:,k];T.append((on_words(Z,v,ps,tabs)+on_words(Z,star(v),ps,tabs))%P)
        masses={(a,b):F.const(mass(L[:,2*a:2*a+2],L[:,2*b:2*b+2])) for a,b in combinations(range(6),2)}
        parts={};sums=np.zeros(4,np.int64)
        for k,A in enumerate(trips[:10]):
            B=tuple(n for n in range(6) if n not in A);idx=trips.index(B)
            sides=[[masses[u] for u in combinations(side,2)] for side in (A,B)]
            m=sum(sides[0]);assert m==sum(sides[1])
            src=sum(2*x[0]*x[1]*x[2]-m*sum(a*b for a,b in combinations(x,2)) for x in sides)
            num=F.mul((T[k]+T[idx])%P,F.const(-pre*src*pow(4,-1,P)).v)
            physical=F.coords;F.coords=cc
            try:vals=[O.quotient(num[:,k0],m.v,(1+k0%2,*O.box[1:]))[0] for k0 in range(4)]
            finally:F.coords=physical
            parts[str(A)]=vals;sums=(sums+vals)%P
        return sums.reshape(2,2).tolist(),parts
