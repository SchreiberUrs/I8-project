"""Pauli action times the two-gravitino SUSY source on the physical A12 upper fixture."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations,combinations
import hard_raw_line as raw
import integrated_source_lines as il
ct,r,s,B=raw.ct,raw.r,raw.s,raw.B
A=(0,2,8,4,5); D=(1,6,9,3,7)
PIN="bc0e8309d7a3fca6c4d2c98c32051ae5de053f49ceb876080060fc5bade4d320"


@lru_cache(maxsize=None)
def bil(m,n):
    def value(axes):
        return sum(c*ct.pairing_sign(m) for j,c in r.blade(axes,n) if j==31^m)
    L=r.clean({1<<i:value((r.dual(i),)) for i in range(11)})
    Dy=r.clean({(1<<i)|(1<<j):value((r.dual(i),r.dual(j))) for i,j in combinations(range(11),2)})
    return L,Dy


@lru_cache(maxsize=None)
def tors(j,k,xi):
    v,m=divmod(j,32); w,n=divmod(k,32)
    P=ct.exterior({1<<v:1},{1<<w:1})
    if not P: return (),()
    L,Dy=bil(m,n)
    if not (L or Dy): return (),()
    flux=ct.exterior(P,Dy)
    conn=[]; flx=[]; sp={xi:1}
    Fc=ct.gamma(flux,sp)
    for i in range(11):
        y=r.dual(i)
        om=s.add((L.get(1<<i,0),P),(1,ct.exterior(L,ct.ins(y,P))))
        ss=ct.gamma(om,sp)
        tt=s.add((1,ct.gamma({1<<y:1},Fc)),(-3,ct.gamma(ct.ins(y,flux),sp)))
        conn.extend((32*i+u,c) for u,c in ss.items())
        flx.extend((32*i+u,c) for u,c in tt.items())
    return tuple(conn),tuple(flx)


def rule(order):
    return [(p,w) for w,g in il.rule(order) for p in g]


def table(h,fs,os,marked,qr):
    out=defaultdict(lambda:defaultdict(Q))
    srcs=([B.wedge(I)[0] for I in combinations(range(11),3) if sum(il.pf.vw(i) for i in I)>=0]
          if marked else range(352))
    for order in os:
        for p,w in qr:
            node=raw.route(h,order,p)[-1]; d=sum(p)
            for src in srcs:
                z0,z1=raw.calculate(h,fs,order,p,src,not marked)
                if marked:
                    du,sg=B.lowered(src)
                    for i,a in node:
                        f,b=B.wedge((i,)+B.items(du))
                        if b:
                            k=Q(w*sg*b*a,d)
                            for j,c in z1.items(): out[j][f]+=k*c
                    f,b=B.wedge((10,)+B.items(du))
                    if b:
                        k=w*sg*b
                        for j,c in z0.items(): out[j][f]+=k*c
                else:
                    for j,c in z1.items(): out[j][src]+=w*c
    return {j:r.clean(z) for j,z in out.items() if r.clean(z)}


def contract(A,M,xi=31):
    x=y=Q(0)
    for k,forms in M.items():
        for j,read in A.items():
            cp,fp=tors(j,k,xi)
            if not (cp or fp): continue
            for scale,sp in enumerate((cp,fp)):
                val=0
                for col,g in sp:
                    for f,c in forms.items():
                        val+=c*g*sum(b*read.get(n,0) for n,b in r.vertex(B.items(f),col))
                if scale: y+=val
                else: x+=val
    return x/16,y/48


if __name__=="__main__":
    import sys
    assert sha256((raw.pf.HERE/"hard_raw_line.py").read_bytes()).hexdigest()==PIN
    h,fs=raw.prepare(0,0,0)
    qa=rule(2) if "--integrate" in sys.argv else [((1,2,3,4,5,6),Q(1))]
    qb=rule(3) if "--integrate" in sys.argv else [((2,1,4,3,6,5),Q(1))]
    for a,d in [(A,D)]:
        X=table(h,fs,[a],False,qa)
        print("RS table",len(X),sum(map(len,X.values())),flush=True)
        Y=table(h,fs,[d],True,qb)
        print("marked table",len(Y),sum(map(len,Y.values())),flush=True)
        v=contract(X,Y)
        print("hard raw oriented Pauli/connection,flux,total",a,d,*v,sum(v),flush=True)
