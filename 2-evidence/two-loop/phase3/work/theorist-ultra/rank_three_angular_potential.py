"""A twenty-derivative ordered potential contraction for the simple and alternate chart poles."""
from rank_three_angular_fields import *
from random import Random
from math import prod
from itertools import permutations
def one(f):return tuple(f.get(1<<j,0) for j in range(11))
def sector(K,C,pairs,ds,last,chart,s,extra=0):
    J=[ivec(K[8],c) for c in C[:8]]
    q=prod(ivec(K[b],ivec(K[a],J[i])).get(0,0) for i,a,b in pairs)
    if not q:return 0
    N=[(1,U,W),(1,W,U)] if chart=='main' else [(1,n,n),(-1/(2*s),add(u,scale(-s,ell)),add(u,scale(-s,ell)))]
    def norm(z):return tuple(sum(w*dot(y,z)*x[i] for w,x,y in N) for i in range(11))
    out=0
    for h,k in [(1,0),(0,1)]:
        v=one(ivec(K[ds[0]],ivec(K[ds[1]],C[9][k])));Z=one(ivec(norm(v) if extra==1 else v,J[last[2]]));B=C[8][h]
        for w,x,y in N:
            X=one(ivec(x,J[last[0]]));Y=one(ivec(y,J[last[1]]))
            out+=w*ivec(norm(Z) if extra==2 else Z,ivec(norm(Y) if extra==3 else Y,ivec(norm(X) if extra==4 else X,B))).get(0,0)
    return q*out
def seek():
    R=Random(86732)
    for row in range(0,227,3):
        L,Ks=RULE['support'][row];mn=[k for count,m in zip(Ks,PAT) for k in [0]*(m-count)+[1]*count];maj=[i for i,z in enumerate(mn) if not z];small=[i for i,z in enumerate(mn) if z]
        for j in range(4):
            K,C=geom(row,j,1,Q(1,2),0);J=[ivec(K[8],c) for c in C[:8]];pairs=[]
            for i in maj:
                choices=[(a,b) for a,b in combinations(range(8),2) if ivec(K[b],ivec(K[a],J[i])).get(0,0)]
                if not choices:break
                pairs.append((i,*R.choice(choices)))
            if len(pairs)<5:continue
            for ds in combinations(range(8),2):
                if not any(ivec(K[ds[0]],ivec(K[ds[1]],c)) for c in C[9]):continue
                for last in permutations(small):
                    v=sector(K,C,pairs,ds,last,'alt',Q(1,2))
                    if v:
                        print('alternate',row,j,pairs,ds,last,'base',v,flush=True);return
    raise ValueError('no alternate control')
if __name__=='__main__':seek()


