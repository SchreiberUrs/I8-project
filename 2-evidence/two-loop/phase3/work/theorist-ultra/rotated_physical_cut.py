"""Exact Gaussian overlaps for independently sheared three-form leaves on a regular cut."""
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import full_physical_pfaffian as f
import symbolic_pfaffian as sy

v,p,ct,r,B=f.v,f.p,f.ct,f.r,f.v.B
HERE=Path(__file__).resolve().parent
PIN="8bf324375e358f4d5148660dee58a9c6d65e401322122e97c0a11ca0f105a085"


def pfaff(A):
    A=[list(z) for z in A]; n=len(A); val=Q(1)
    for a in range(0,n,2):
        b=a+1; pivot=next((i for i in range(b,n) if A[a][i]),None)
        if pivot is None: return 0
        if pivot!=b:
            A[pivot],A[b]=A[b],A[pivot]
            for z in A: z[pivot],z[b]=z[b],z[pivot]
            val=-val
        c=A[a][b]; val*=c
        for i in range(b+1,n):
            for j in range(i+1,n):
                A[i][j]-=Q(A[a][i]*A[b][j]-A[a][j]*A[b][i],c)
                A[j][i]=-A[i][j]
    return val


def skew(edges):
    M=[[0]*5 for i in range(5)]
    for i,j,c in edges: M[i][j]=c; M[j][i]=-c
    return M


def rotated_vacuum(frame,M):
    mom,idx,outer,cs,ds,norms=frame
    rows=[]
    for s in ds:
        image=ct.spin_rotate({s:1},M)
        rows.append([image.get(m,0)*v for m,v in zip(ds,norms)]+[image.get(m,0) for m in cs])
    for j in range(8):
        k=next(i for i in range(j,8) if rows[i][j])
        rows[k],rows[j]=rows[j],rows[k]
        a=rows[j][j]; rows[j]=[Q(x,a) for x in rows[j]]
        for i in range(8):
            if i!=j and rows[i][j]:
                c=rows[i][j]; rows[i]=[x-c*y for x,y in zip(rows[i],rows[j])]
    H=[[-x for x in z[8:]] for z in rows]
    assert all(H[i][j]==-H[j][i] for i in range(8) for j in range(8))
    return H


def overlap(P,F,rot):
    legs=sorted(rot); I=[8*(leg+1)+i for leg in legs for i in range(8)]; n=len(I)
    A=[[Q(0)]*(2*n) for _ in range(2*n)]
    for i in range(n):
        A[i][n+i]=1; A[n+i][i]=-1
        for j in range(n): A[i][j]=P[I[i]][I[j]]
    for k,leg in enumerate(legs):
        H=rotated_vacuum(F[leg+1],rot[leg])
        for i in range(8):
            for j in range(8): A[n+8*k+i][n+8*k+j]=-H[i][j]
    return (-1)**(n*(n-1)//2)*pfaff(A)


def transport(z,i,h):
    delta={1<<j:h[j] for j in range(5,10) if h[j]}
    out={}
    for mask,a in z.items():
        e={0:a}
        for j in B.items(mask):
            term={1<<j:1}
            if j==i: term=v.s.add((1,term),(1,delta))
            if j<5 and h[5+j]: term=v.s.add((1,term),(-h[5+j],{1<<(5+i):1}))
            e=ct.exterior(e,term)
        out=v.s.add((1,out),(1,e))
    return out


def direct(rot):
    ps,_=v.s.waves(p.order,p.point,Q(1))
    z=ct.bc.tester(p.right,ps[-1])
    for j in range(4,-1,-1):
        T=tuple(5+i for i in range(5) if i not in (j,p.seed[j]))
        C={B.wedge(T)[0]:Q(1)}
        h=tuple(y-x for x,y in zip(ps[j],ps[j+1]))
        if j in rot: C=transport(ct.rotate(C,rot[j]),j,h)
        F=v.s.derivative(h,C,1)
        z=v.s.bos(z,F,ps[j],ps[j+1])
    return sum(a*c*B.inner(i,k) for i,a in ct.bc.tester(p.left,ps[0]).items()
               for k,c in z.items() if k>0)


if __name__=="__main__":
    assert sha256((HERE/"full_physical_pfaffian.py").read_bytes()).hexdigest()==PIN
    A,F=f.full(p.order,p.point); seed=sy.seed(sy.abscissa(p.point))
    M=skew(((0,1,1),(0,3,-1),(1,2,2),(2,4,1),(3,4,1)))
    N=skew(((0,4,1),(0,3,2),(1,4,2),(1,3,-1),(2,3,-3)))
    tested=[{}, {0:M},{1:M},{3:N},{1:M,4:N},{0:M,1:N,3:M},
            {0:M,1:N,2:N,3:M,4:N}]
    for rot in tested:
        z=seed*overlap(A,F,rot); d=direct(rot)
        print(tuple(rot),z,d,flush=True)
        assert z==d

