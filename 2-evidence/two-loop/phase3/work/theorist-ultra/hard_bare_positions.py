"""Chern-Simons sector with every position of one bare rigid SUSY mark on the all-form line."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import prod
from hashlib import sha256
from time import monotonic
import sys
import hard_bare_cs as cs
bm,raw,hp,s,r,B=cs.bm,cs.raw,cs.hp,cs.s,cs.r,cs.B
PIN="78fee137493a6eab5da428ec5b647019dfc57c54d0429cf583f3fe9a73b9aa2c"

@lru_cache(maxsize=None)
def gamma(F,j):
    z=defaultdict(int)
    for f,c in F:
        for k,b in r.blade(B.items(f),j):z[k]+=c*b
    return tuple(r.clean(z).items())

def prefix(P,fs,o,pos,z,y):
    for j in reversed(range(pos)):
        F=fs[o[j]][1]
        z=cs.act(z,lambda k:gamma(F,k)); y=cs.act(y,lambda k:gamma(F,k))
        z,y=raw.lin(z,P[j],bm.slash),s.add((1,raw.lin(z,bm.n,bm.slash)),(1,raw.lin(y,P[j],bm.slash)))
    return z,y

def incoming(P,fs,o,end,src):
    z={src:1};y={}
    for j in reversed(range(end,5)):
        F=fs[o[j]][1]; L,R=P[j:j+2]
        z,y=raw.bos(z,F,L,R),s.add((1,raw.bos(z,F,bm.n,bm.n)),(1,raw.bos(y,F,L,R)))
        if not z and not y:break
    return z,y

def path(P,fs,o,pos,shift,src):
    z,y=incoming(P,fs,o,pos+shift,src)
    if not z and not y:return []
    if shift:
        F=fs[o[pos]][1]
        z=cs.act(z,lambda j:cs.previous(F,j)); y=cs.act(y,lambda j:cs.previous(F,j))
        z,y=raw.lin(z,P[pos],bm.slash),s.add((1,raw.lin(z,bm.n,bm.slash)),(1,raw.lin(y,P[pos],bm.slash)))
        return [(2,*prefix(P,fs,o,pos,z,y))]
    out=[]
    for t,sg in ((0,-1),(1,1)):
        # c.left uses +p in F(p,C). Reverse this derivative on incoming dynamical C.
        col=lambda j:tuple((m,sg*c) for m,c in cs.left(j)) if (j<0)==bool(t) else ()
        u=cs.act(z,col);v=cs.act(y,col)
        if u or v:out.append((t,*prefix(P,fs,o,pos,u,v)))
    return out

def one(h,fs,o,pos,reads,den,skip=True):
    qs=[Q(0)]*3
    if skip and (pos>2 or 8 in o[:pos]):return qs
    for shift in range(1+int(pos<5)):
        sites=list(range(6))
        if shift:sites[pos+1]=pos
        for w,pts in hp.il.rule(2):
            acc=[0]*3
            for p in pts:
                P=bm.route(h,o,p,sites)
                for src,axes in reads.items():
                    for t,z,y in path(P,fs,o,pos,shift,src):
                        acc[t]+=cs.dot(axes.get(10,{}),z)
                        for ax,x in P[-1]:
                            if ax in axes:acc[t]+=x*cs.dot(axes[ax],y)
            scale=w/(den*24*6**(5-pos-shift)*12**pos*prod(fs[i][2] for i in o)*sum(pts[0])**5)
            for t in range(3):qs[t]+=acc[t]*scale
    return qs

def main():
    assert sha256((cs.HERE/"hard_bare_cs.py").read_bytes()).hexdigest()==PIN
    h,fs=raw.prepare(0,0,0);reads,den,_=cs.sewn_mixed()
    if "--check-pruning" in sys.argv:
        for o,pos in (((0,2,8,4,5),3),((8,2,4,5,0),1),((0,2,4,8,5),4),
                      ((0,2,8,4,5),4),((0,2,4,5,8),5),((0,2,4,8,5),5),((2,0,4,5,8),3)):
            a=one(h,fs,o,pos,reads,den,False);assert not any(a),(o,pos,a)
        print("seven skipped allocations checked through both pinch maps",flush=True)
    allans=[[Q(0)]*3 for pos in range(6)];counts=[0]*6;start=monotonic()
    orders=permutations(bm.labels) if "--full" in sys.argv else [bm.labels]
    for i,o in enumerate(orders):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        for pos in range(3):
            q=one(h,fs,o,pos,reads,den);counts[pos]+=bool(sum(q))
            for t in range(3):allans[pos][t]+=q[t]
            if not i:print("first order",pos,*q,sum(q),flush=True)
        if (i+1)%20==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    for j,q in enumerate(allans):print("position",j,*q,"sum",sum(q),"nonzeros",counts[j],flush=True)
    for a in (1,-1):
        print("prefix sign",a,"total",sum(a**i*sum(z) for i,z in enumerate(allans)),flush=True)
if __name__=="__main__": main()
