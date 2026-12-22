"""Exact normal symbols on one open Spin orbit of (lambda,[bar M]).

Exterior representation uses r_0,...,r_14 followed by nine normal D's.
Finite dense Clifford products have small certified int64 bounds. Wedge
coefficients and final contractions use Python arbitrary-precision integers.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd,prod
import numpy as np
from E0003_contact import AX,BASIS,PAIRS,SIG,blade,coordinates,pairing,rref
from E0004_barred import Wof,biv
from E0004_plucker import lower,three_form

W=(0,1,2,5,6,7,10)
RCOUNT=15
DBITS=9


def gmatrix(indices):
    return np.asarray([blade(indices,e) for e in BASIS],dtype=np.int64).T


G=tuple(gmatrix((i,)) for i in AX)
C=np.asarray([[pairing(x,y) for y in BASIS] for x in BASIS],dtype=np.int64)
SIGNS=np.asarray(SIG,dtype=np.int64)
TRI=list(combinations(AX,3))
FIVE=list(combinations(AX,5))


def bilmat(v,indices):
    return int(v@C@gmatrix(indices)@v)


def unit(i):
    v=np.zeros(11,dtype=np.int64)
    v[i]=1
    return v


def exterior2(v,w):
    return np.outer(v,w)-np.outer(w,v)


def common_gcd(values):
    out=0
    for arr in values:
        for x in arr.flat:
            out=gcd(out,int(x))
    return out or 1


def skewpoly(m,shift=RCOUNT):
    return {(1<<(shift+i))|(1<<(shift+j)):2*int(m[i,j]) for i,j in combinations(range(len(m)),2) if m[i,j]}


def linearpoly(v,shift=RCOUNT):
    return {1<<(shift+i):int(x) for i,x in enumerate(v) if x}


def rgraft(out,rm,vals,fac=1):
    for dm,x in vals.items():
        if x:
            out[rm|dm]=out.get(rm|dm,0)+fac*x


def signmask(mask):
    # Bit i of the result counts occupied slots strictly above i, modulo 2.
    v=mask>>1
    v^=v>>1
    v^=v>>2
    v^=v>>4
    v^=v>>8
    v^=v>>16
    v^=v>>32
    return v


def cross(a,b):
    return -1 if (signmask(a)&b).bit_count()&1 else 1


def wedge(a,b):
    if len(b)>len(a):
        # All calls use polynomials homogeneous in exterior parity.
        sign=-1 if a and b and (next(iter(a)).bit_count()&next(iter(b)).bit_count()&1) else 1
        out=wedge(b,a)
        return out if sign==1 else {m:-v for m,v in out.items()}
    out=defaultdict(int)
    bb=list(b.items())
    for u,coef in a.items():
        neg=signmask(u)
        for v,val in bb:
            if u&v: continue
            term=coef*val
            out[u|v]+= -term if (neg&v).bit_count()&1 else term
    return {m:x for m,x in out.items() if x}


class Frame:
    def __init__(self):
        lv,bv,_,_,_=coordinates(1)
        self.l=np.asarray(lv,dtype=np.int64)
        self.mb=np.asarray(biv(bv,bv),dtype=np.int64)
        self.mbd=self.mb*SIGNS[:,None]*SIGNS
        self.ml=np.asarray(biv(lv,lv),dtype=np.int64)*SIGNS[:,None]*SIGNS
        self.eta=int((self.ml*self.mb).sum())
        f=[unit(3)+unit(8),unit(4)+unit(9)]
        e=[unit(3)-unit(8),unit(4)-unit(9)]
        self.P=[exterior2(fa,unit(i)) for fa in f for i in W]+[sum(exterior2(a,b) for a,b in zip(f,e))]
        self.pd=[p*SIGNS[:,None]*SIGNS for p in self.P]
        assert all(not (self.mb-2*exterior2(*f)).flat[i] for i in range(121))
        all_norm=np.asarray([self.l@C@g for g in G])
        _,ind=rref(all_norm.T.tolist(),11)
        self.ind=list(ind)
        self.J=all_norm[self.ind]
        assert len(self.ind)==9
        self.cg=[C@g for g in G]
        self.five={key:bilmat(self.l,key) for key in FIVE}
        self.three=[three_form(self.mbd.tolist(),p.tolist()) for p in self.pd]
        self.K=[];self.A=[]
        for row in self.three:
            k=defaultdict(int)
            for (tri,five),v in row.items(): k[tri]+=int(v)*self.five[five]
            self.K.append(k)
            self.A.append(sum((v*prod(SIG[i] for i in tri)*gmatrix(tri)@C for tri,v in k.items() if v),
                              np.zeros((32,32),dtype=np.int64)))
        self.Aunit=common_gcd(self.A)
        self.A=[a//self.Aunit for a in self.A]
        assert all(not (a+a.T).any() for a in self.A)
        self.JA=[self.J@a for a in self.A]
        self.qdd=[k@self.J.T for k in self.JA]
        self.b1={}
        for s,a in enumerate(self.qdd):
            rgraft(self.b1,1<<s,skewpoly(a))
        coeff=[]
        for p in self.P:
            v=np.asarray(Wof(lv,self.mb.tolist(),p.tolist()),dtype=np.int64)
            coeff.append((v[[3,4]]@self.J.T))
        self.Runit=common_gcd(coeff)
        self.R=[{},{}]
        for s,v in enumerate(coeff):
            for j in range(2):
                rgraft(self.R[j],1<<s,linearpoly(v[j]//self.Runit))
        self.spin_biv=sum((int(self.mbd[a,b])*gmatrix((a,b)) for a,b in PAIRS if self.mbd[a,b]),
                          np.zeros((32,32),dtype=np.int64))
        self.v0=[g@self.spin_biv@self.l for g in G]
        self.Vunit=common_gcd(self.v0)
        self.v0=[v//self.Vunit for v in self.v0]

    @lru_cache(None)
    def cliff_DD_DD(self,k):
        # The leading one-contraction term of the triple path with two DD
        # operands. A commutator of their even Clifford quadratics gives
        # 2D(A_s g A_t - A_t g A_s)D after antisymmetrizing the r-slots.
        a={}
        for s,t in combinations(range(15),2):
            cur=self.JA[s]@self.cg[k]@self.JA[t].T
            rgraft(a,(1<<s)|(1<<t),skewpoly(cur-cur.T),-2)
        return a

    @lru_cache(None)
    def rprod(self,u,v):
        out={0:1}
        for j,n in enumerate((u,v)):
            for _ in range(n):
                out=wedge(out,self.R[j])
        return out


if __name__=="__main__":
    import json
    F=Frame()
    print(json.dumps(dict(normal_axis_pivots=F.ind,eta=F.eta,unit_divisors=[F.Aunit,F.Runit,F.Vunit],
                          b1_normal_monomials=len(F.b1),R1_sizes=list(map(len,F.R)),
                          r1_powers=[len(F.rprod(k,4-k)) for k in range(5)],
                          cubic_pair_sizes=[len(F.cliff_DD_DD(i)) for i in AX])))
