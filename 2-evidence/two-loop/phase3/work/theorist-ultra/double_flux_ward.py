"""Ward reduction of the two-flux denominator pinch against the HHFF contact."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import hard_flux_contact as fc
s,ct,B,r,bm,raw=fc.s,fc.ct,fc.B,fc.r,fc.bm,fc.raw
gm=bm.gm

def vector(z):
    return {1<<i:a for i,a in enumerate(z) if a}

def metric_action(H,p):
    z=defaultdict(int)
    for a,b,c in H:
        z[1<<a]+=c*p[r.dual(b)]
    return r.clean(z)

def tensor_inner(H,J):
    return sum(x*y for a,b,x in H for c,d,y in J if a==r.dual(c) and b==r.dual(d))

def stress2(F,G):
    def X(i,j):
        return gm.ip(ct.ins(r.dual(i),F),ct.ins(r.dual(j),G))
    return tuple((i,j,v) for i in range(11) for j in range(11)
                 if (v:=X(i,j)+X(j,i)-int(i==r.dual(j))*gm.ip(F,G)))

def vect(F,C):
    return r.clean({1<<i:gm.ip(ct.ins(r.dual(i),F),C) for i in range(11)})

def dualform(W):
    z={}
    for f,c in W.items():
        m=B.full^f;lo,sg=B.lowered(m)
        z[lo]=c*sg*B.wedge(B.items(m)+B.items(f))[1]
    return r.clean(z)

def effective2(F,G,src,K):
    # Twice the residual -V(F,C1[G])-V(G,C1[F])-2 dJ(H) L.
    if src>0:
        z={src:1}; W=ct.exterior(F,G); u=ct.exterior(vector(K),z)
        return r.clean({1<<i:-2*ct.exterior(ct.ins(r.dual(i),W),u).get(B.full,0) for i in range(11)})
    J=stress2(F,G);H=fc.tensor(src)
    A=metric_action(J,K)
    V=metric_action(H,[A.get(1<<j,0) for j in range(11)])
    return s.add((2,V),(-tensor_inner(H,J),vector(K)))

def original(F,G,src,K,hf,hg):
    L=tuple(a-b-c for a,b,c in zip(K,hf,hg));Z={src:1};Y={}
    for A,D,hh in ((F,G,hg),(G,F,hf)):
        p=tuple(a-b for a,b in zip(K,hh))
        C={i:x for i,x in s.bos(Z,D,p,K).items() if i>0}
        Y=s.add((1,Y),(-2,vect(A,C)))
    matter=fc.J4(tuple(F.items()),tuple(G.items()),src)
    H=tuple((a,b,c*x) for j,x in matter for a,b,c in fc.tensor(j))
    return s.add((1,Y),(-1,metric_action(H,L)))

def main():
    h,fs=raw.prepare(0,0,0);K=tuple(map(Q,(2,-1,3,0,4,1,2,-3,4,-2,3)));ctest=0;htest=0
    for a,b in ((0,2),(4,7),(0,8),(2,8),(6,8),(7,8)):
        F={i:Q(x) for i,x in fs[a][1]};G={i:Q(x) for i,x in fs[b][1]}
        for j in bm.pf.bp.allC+bm.pf.bp.allH:
            z=effective2(F,G,j,K);v=original(F,G,j,K,h[a]+(0,)*6,h[b]+(0,)*6)
            assert z==v,(a,b,j,z,v)
            if b<8:assert not z
            ctest+=bool(z) and j>0;htest+=bool(z) and j<0
    print("1386 complete two-flux Ward columns; nonzero charged C,H",ctest,htest,flush=True)
if __name__=="__main__":main()
