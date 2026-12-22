"""Open current with the actual rigid ghost on a bare spin-FP mixing mark at its endpoint."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations,combinations
from math import prod
from hashlib import sha256
import hard_raw_line as raw
import ghost_mark_reduction as gm
v,pf,ct,s,r,B=gm.v,gm.pf,gm.ct,gm.s,gm.r,gm.B
xi=31; ep={xi:1}; n=raw.normal
labels=(0,2,8,4,5)


def route(h,o,point,sites):
    part=[(0,)*5]
    for i in o: part.append(tuple(x+y for x,y in zip(part[-1],h[i])))
    means=[sum(point[j]*part[k][i] for j,k in enumerate(sites)) for i in range(5)]
    return [raw.sparse(tuple(sum(point)*x-a for x,a in zip(z,means))) for z in part]


def fields(z):
    return {j:a for j,a in z.items() if j<0},{j:a for j,a in z.items() if j>0}


def endpoint(z):
    H,C=fields(z)
    return s.add((-Q(1,12),ct.gamma(C,ep)),(-Q(pf.bp.tr(H),8),ep))


def residual(p,z,F):
    _,C=fields(z)
    if not C: return {}
    V=r.clean({1<<i:-gm.ip(ct.ins(r.dual(i),F),C) for i in range(11)})
    return s.add((Q(1,4),ct.gamma({1<<i:a for i,a in p},ct.gamma(V,ep))))


def collapsed(h,fs,o,point,src):
    den=prod(fs[i][2] for i in o); d=sum(point); out=[]
    for shift in (0,1):
        P=route(h,o,point,(0,1,2,3,4,5) if not shift else (0,0,2,3,4,5))
        Z={src:1}; slope={}
        for j in range(4,shift-1,-1):
            F=fs[o[j]][1]
            slope=s.add((1,raw.bos(slope,F,P[j],P[j+1])),(1,raw.bos(Z,F,n,n)))
            Z=raw.bos(Z,F,P[j],P[j+1])
        if shift:
            F=dict(fs[o[0]][1])
            val=s.add((1,residual(P[0],slope,F)),(1,residual(n,Z,F)))
        else: val=endpoint(slope)
        out.append(s.add((Q(1,den*6**(5-shift)*d**4),val)))
    return out


@lru_cache(maxsize=None)
def mark(axis,src):
    p=tuple(Q(i==axis) for i in range(11))
    Z={src:Q(1)}
    T=s.superh(p,Z,xi) if src<0 else s.superflux(s.derivative(p,Z,1),xi)
    z=pf.bp.filt.trace(T)
    assert all((12*c).denominator==1 for c in z.values())
    return tuple((j,int(12*c)) for j,c in z.items())


def slash(axis,j): return r.blade((axis,),j)


def differentiated(h,fs,o,p,src):
    P=route(h,o,p,(0,1,2,3,4,5)); d=sum(p)
    factor=Q(p[0],12*6**5*prod(fs[i][2] for i in o)*d**5)
    def jets(axes):
        # Each formal variable is square-zero; 3 distinct copies of n give 3! times [q^3].
        Z={0:{src:1}}
        variables=[((a,1),) for a in axes]
        for step in range(7):
            if step<5:
                j=4-step; F=fs[o[j]][1]
                act=lambda z:raw.bos(z,F,P[j],P[j+1])
                diff=lambda z,v:raw.bos(z,F,v,v)
            else:
                col=mark if step==5 else slash
                act=lambda z:raw.lin(z,P[0],col)
                diff=lambda z,v:raw.lin(z,v,col)
            W={}
            for mask,z in Z.items():
                W[mask]=s.add((1,W.get(mask,{})),(1,act(z)))
                for i,v in enumerate(variables):
                    bit=1<<i
                    if not bit&mask:
                        k=mask|bit
                        W[k]=s.add((1,W.get(k,{})),(1,diff(z,v)))
            Z=W
        return Z[7]
    return s.add((factor/6,jets((10,10,10))),
                 *((factor/2,jets((10,i,5+i))) for i in range(5)))


if __name__=="__main__":
    import sys
    h,fs=raw.prepare(0,0,0); point=(1,2,3,4,5,6)
    os=(labels,(0,2,4,5,8),(8,0,2,4,5),(5,4,8,2,0))
    if "--scan" in sys.argv:
        for o in os:
            found=[]
            for I in combinations(range(11),3):
                src=B.wedge(I)[0]; a,b=collapsed(h,fs,o,point,src)
                if s.add((1,a),(1,b)): found.append((src,len(a),len(b)))
            print(o,len(found),found[:10],flush=True)
    else:
        o=tuple(map(int,sys.argv[1])) if len(sys.argv)>1 else labels
        src=int(sys.argv[2]) if len(sys.argv)>2 else 448
        rule=r.cut.quadrature()
        ys=[{},{}]; direct={}
        for p,w in rule:
            for k,z in enumerate(collapsed(h,fs,o,p,src)): ys[k]=s.add((1,ys[k]),(w,z))
            direct=s.add((1,direct),(w,differentiated(h,fs,o,p,src)))
        total=s.add((1,ys[0]),(1,ys[1]))
        assert direct==total,(direct,total)
        print("source,order",src,o,"two pinches and direct seven denominators",ys,direct,flush=True)

