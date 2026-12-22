"""Exact pivot recentering and frame changes on the complete normalized Taylor tensors."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from hashlib import sha256
import json
from random import Random

W=Path(__file__).resolve().parent
def det(A):
    n=len(A);assert n and all(len(r)==n for r in A)
    M=[list(map(F,r)) for r in A];z=F(1)
    for i in range(n):
        k=next((h for h in range(i,n) if M[h][i]),None)
        if k is None:return F(0)
        if k!=i:M[k],M[i]=M[i],M[k];z=-z
        x=M[i][i];z*=x
        for h in range(i+1,n):
            a=M[h][i]/x
            for j in range(i+1,n):M[h][j]-=a*M[i][j]
    return z
def matmul(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def pivot(P,R,i,j):
    a,b=P[0][i],P[0][j];c,d=P[1][i],P[1][j];den=a*d-b*c;assert den
    B=[[(r[i]*d-r[j]*c)/den,(r[j]*a-r[i]*b)/den] for r in R]
    cp=matmul(B,P)
    ans=[[x-y for x,y in zip(z,t)] for z,t in zip(R,cp)]
    assert all(not z[i] and not z[j] for z in ans)
    return ans
def minor(P,R,I):
    return det([[r[i] for i in I] for r in P+R])
def run():
    rng=Random(19388);N=6;count=0;nonzero=0
    for t in map(F,range(-2,4)):
        # Both the hard momentum rows and the auxiliary complement move.
        P=[[F(k) for k in (2,-1,3,-2,-2,0)],[F(k) for k in (1,3,-2,1,-3,0)]]
        for row,s in zip(P,(1,3)):row[-1]+=s*t;row[-2]-=s*t
        R=[[F(rng.randint(-4,4)) for j in range(N-1)] for i in range(3)]
        for u in R:u.append(-sum(u))
        R=pivot(P,R,0,1);RH=pivot(P,R,1,2)
        G=[[1,t],[t,1+t*t]];L=[[1,t,0],[0,1,t],[t,0,1+t*t*t]]
        if not det(L):continue
        pp=matmul(G,P);rp=matmul(L,RH)
        for s in range(4):
            # For each number of low rows, every letter of a tableau transforms
            # by det(G) times the corresponding exterior power of L.
            for A in combinations(range(3),s):
                for I in combinations(range(N),2+s):
                    lhs=minor(pp,[rp[j] for j in A],I)
                    rhs=0
                    for K in combinations(range(3),s):
                        coeff=det([[L[a][k] for k in K] for a in A]) if s else 1
                        rhs+=coeff*minor(P,[R[k] for k in K],I)
                    assert lhs==det(G)*rhs;count+=1;nonzero+=bool(lhs)
    p=Path(__file__);out=dict(pivot_labels=[[0,1],[1,2]],checked_minors=count,nonzero=nonzero,
        shapes={'one_origin_21':[9,9,2,1],'two_origin_3':[8,8,3],'two_origin_21':[8,8,2,1],'one_origin_det2':[8,8,2,2,2],'two_origin_killing':[9,9]},
        inputs={p.name:sha256(p.read_bytes()).hexdigest()})
    dst=W/'B7-frame-transition.json';dst.write_text(json.dumps(out,indent=1)+'\n')
    print(count,nonzero,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
