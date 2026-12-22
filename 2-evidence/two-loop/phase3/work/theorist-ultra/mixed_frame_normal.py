"""First normal component for different leaf frames and nonextremal conserved testers."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
from hashlib import sha256
import rotated_physical_cut as rot
f,v,p,ct,r,B=rot.f,rot.v,rot.p,rot.ct,rot.r,rot.B
s=v.s
HERE=Path(__file__).resolve().parent
PIN="43814d47033f6722c56b57d0234ad85cda19aeb9413d15ca320b752c0d3e0957"


def scaled(M,c): return [[c*x for x in row] for row in M]


def lower_spin(mask,M):
    z={mask:1}
    for i,j in combinations(v.U,2):
        c=Q(M[i][j],2)
        if c:
            z=s.add((1,z),*((a*c,dict(r.blade((i+5,j+5),m))) for m,a in z.items()))
    return z


def endpoint_vacuum(frame,M):
    _,_,_,cs,ds,norms=frame
    rows=[]
    for m in ds:
        z=lower_spin(m,M)
        rows.append([z.get(i,0)*a for i,a in zip(ds,norms)]+[z.get(i,0) for i in cs])
    for j in range(8):
        k=next(i for i in range(j,8) if rows[i][j]); rows[j],rows[k]=rows[k],rows[j]
        a=rows[j][j]; rows[j]=[Q(x,a) for x in rows[j]]
        for i in range(8):
            if i!=j and rows[i][j]:
                c=rows[i][j]; rows[i]=[x-c*y for x,y in zip(rows[i],rows[j])]
    H=[[-x for x in z[8:]] for z in rows]
    assert all(H[i][j]==-H[j][i] for i in range(8) for j in range(8))
    return H


def overlap(P,F,mats,z):
    legs=sorted(mats)
    I=[8*j+i for j in legs for i in range(8)]
    n=len(I); A=[[Q(0)]*(2*n) for _ in range(2*n)]
    for i in range(n):
        A[i][n+i]=1; A[n+i][i]=-1
        for j in range(n): A[i][j]=P[I[i]][I[j]]
    for k,leg in enumerate(legs):
        outer=leg in (0,6)
        m=scaled(mats[leg],Q(1,z) if outer else z)
        H=(endpoint_vacuum if outer else rot.rotated_vacuum)(F[leg],m)
        for i in range(8):
            for j in range(8): A[n+8*k+i][n+8*k+j]=-H[i][j]
    return (-1)**(n*(n-1)//2)*rot.pfaff(A)


def lower_form(I,a,M):
    z={0:1}
    for u in I:
        w={1<<u:1}
        for i in v.U:
            if M[i][u]:
                w=s.add((1,w),(M[i][u],{1<<(5+i):1,1<<5:-a[i]/a[0]}))
        z=ct.exterior(z,w)
    return z


def direct(mats):
    nodes=[tuple(Q(x,sum(p.point)) for x in a)+(Q(0),)*6 for a in r.cut.routed(p.order,p.point)]
    nil=rot.skew(())
    L=lower_form(p.left,nodes[0],mats.get(0,nil))
    Z=lower_form(p.right,nodes[5],mats.get(6,nil)); slope={}
    normal=(0,)*10+(1,)
    for j in range(4,-1,-1):
        T=tuple(5+i for i in range(5) if i not in (j,p.seed[j]))
        C={B.wedge(T)[0]:Q(1)}
        if j+1 in mats: C=ct.rotate(C,mats[j+1])
        F=s.derivative(tuple(y-x for x,y in zip(nodes[j],nodes[j+1])),C,1)
        slope=s.add((1,s.bos(slope,F,nodes[j],nodes[j+1])),(1,s.bos(Z,F,normal,normal)))
        Z=s.bos(Z,F,nodes[j],nodes[j+1])
    pair=lambda A: sum(x*y*B.inner(i,k) for i,x in L.items() for k,y in A.items() if k>0)
    return pair(Z),pair(slope)


if __name__=="__main__":
    assert sha256((HERE/"rotated_physical_cut.py").read_bytes()).hexdigest()==PIN
    A,F=f.full(p.order,p.point)
    seed=rot.sy.seed(rot.sy.abscissa(p.point))
    M=rot.skew(((0,1,1),(0,3,-1),(1,2,2),(2,4,1),(3,4,1)))
    N=rot.skew(((0,4,1),(0,3,2),(1,4,2),(1,3,-1),(2,3,-3)))
    for mats in ({0:M,4:N},{0:N,2:M,6:M},{0:N,1:M,2:N,4:M,6:M}):
        degree=3*sum(i not in (0,6) for i in mats)
        values=[seed*overlap(A,F,mats,j) for j in range(1,degree+2)]
        const=sum((-1)**i*comb(degree+1,i+1)*a for i,a in enumerate(values))
        base,slope=direct(mats)
        print("legs",tuple(mats),"at one",values[0],"Pfaffian constant",const,"direct jets",base,slope,flush=True)
        assert base==0 and slope==const

