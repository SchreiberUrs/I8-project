"""Physical common-minus-marked triple residue on the raised-k1 strict B0 flag.
Expand first in one joint radius over Q(x,y,e), then in the small ordered ratios."""
from A0011_wall_series import Series,Rat,s,r,x,y,e,extract,ZERO
from A0011_velocity_source import rays,central,bw
from B6_wall_symbol import words
from B6_gx_wallfive import data as five
from itertools import combinations
from math import prod
from functools import cache
from flint import fmpq, fmpq_mat
import json,sys
def br(a,b):return a[0]*b[1]-a[1]*b[0]
def frames(ss,rs,xi):
    soft=[(a,s(1)) for a in xi]
    h=((1,0),(0,1),(-1,-1));hr=[[s(q)-sum(a*v[k] for a,v in zip(ss,rs))/3 for k,q in enumerate(row)] for row in h]
    hl=[[s(1),s(0)] for _ in h]
    for k in (0,1):
        A,B=[sum(a*(int(k==0)-l[k])*v[m] for a,v,l in zip(ss,rs,soft)) for m in (0,1)]
        for row,c in zip(hl,((2*A-B)/3,(2*B-A)/3,-(A+B)/3)):row[k]+=c
    return hl+soft,hr+[[a*q for q in v] for a,v in zip(ss,rs)]
def determinants(l,t,side):
    return sum(br(l[i],l[j])*br(t[j],t[i]) for i,j in combinations(side,2))
def close(z,n):
    if not z.at(n):return z.tighten(n+1)
    return z.tighten(n)
def factor(A,j,alpha,velocity,rs=None,balanced=True):
    A=tuple(A);other=[k for k in range(3,7) if k!=j]
    rs=rays() if rs is None else rs;xi=list(map(s,central.XI));xi[0]+=s(e)
    T=s(1).shift(1)
    def spin(z):
        sc=dict(zip(other,[s(x)*T,s(y)*T,T]));sc[j]=T*z
        ss=[sc[k] for k in range(3,7)]
        if balanced:return frames(ss,rs,xi)
        hl=[[s(1),s(0)] for _ in range(3)];ell=[(a,s(1)) for a in xi]
        for i in range(2):
            for k in range(2):hl[i][k]-=sum(a*v[i]*q[k] for a,v,q in zip(ss,rs,ell))
        return hl+ell,[(s(1),s(0)),(s(0),s(1)),(s(-1),s(-1))]+[[a*q for q in v] for a,v in zip(ss,rs)]
    V=fmpq_mat([[k**i for i in range(5)] for k in range(5)]).inv()
    vals=[determinants(*spin(k),A).tighten(1).shift(-1) for k in range(5)]
    # Interpolation in Z is exact: hard momentum is quadratic and its 2x2
    # determinant has degree at most four. Divide off one radial power.
    D=[sum(vals[k]*V[h,k] for k in range(5)) for h in range(5)]
    assert all(not D[k].at(0) for k in range(2,5));unit=D[1].at(0);assert unit
    def evalp(C,z):
        u=C[-1]
        for v in reversed(C[:-1]):u=u*z+v
        return u
    def rootco(k):
        zz=Series(0,lambda i:Z.at(i) if i<k else ZERO)
        return -evalp(D,zz).at(k)/unit
    Z=Series(0,rootco);assert Z.at(0)
    slope=evalp([k*D[k] for k in range(1,5)],Z)
    l,t=spin(Z);tail=tuple(i for i in range(7) if i not in A)
    mat=[[sum(l[i][a]*t[i][b] for i in A) for b in range(2)] for a in range(2)]
    col=next(b for b in range(2) if mat[0][b].at(0))
    l=l+[(s(1),mat[1][col]/mat[0][col])];t=t+[mat[0]]
    @cache
    def lb(i,k):return br(l[i],l[k])
    @cache
    def db(i,k):return br(t[i],t[k])
    @cache
    def mass(i,k):
        if i==k:return s(0)
        # All physical pair masses vanish to order >=1.
        return (lb(i,k)*db(k,i)).tighten(1)
    # Complementary quartic ratio; obtain minimal denominator valuation.
    four=A+(7,);pairs=list(combinations(four,2))
    i,k=A[:2]  # hard-hard (two hards) or hard-soft; both leading brackets are units after radial scaling.
    a,b=[h for h in four if h not in (i,k)]
    quartic=(lb(a,b)/db(i,k))**4
    pi=prod(mass(i,k) for i,k in combinations(A,2))
    rr=(7,)+tail;mm=[[mass(i,k) for k in rr] for i in rr]
    M,S,p,delta=five(mm)
    def pt(seq):
        ls=[rr[h] for h in seq]
        return 1/prod(db(i,k) for i,k in zip(ls,ls[1:]+ls[:1]))
    L=[pt(q) for q in ((0,1,2,4,3),(0,2,1,4,3))];R=[pt(q) for q in ((0,1,2,3,4),(0,2,1,3,4))]
    H=sum(L[i]*S[i][k]*R[k] for i in range(2) for k in range(2))
    G=sum(L[i]*S[i][h]*M[h][k]*R[k] for i in range(2) for h in range(2) for k in range(2))
    fivebody=2*((p/3+pi)*G+delta*H)
    def minor(k):
        ids=(0,1,k);signs=(1,-1,1);inside=[i in A for i in ids]
        if all(inside) or not any(inside):return None
        # The sum over all three attachments is the Schouten identity.
        v=sum(inside)==1;h=inside.index(v);b,c=[i for a,i in enumerate(ids) if a!=h]
        q=(signs[h] if v else -signs[h])*db(b,c)*db(7,ids[h])
        return q.tighten(q.order())
    ws=[minor(k) for k in range(3,7)]
    trace=sum(val*prod(w**d for w,d in zip(ws,p) if d) for p,val in words(0,j-2).items() if all(not d or w is not None for w,d in zip(ws,p)))
    if isinstance(trace,int) and trace==0:return '0'
    weight=alpha[j-3];rho=(T*Z)**(weight+1)
    residue=-quartic*fivebody*trace/(840*slope*rho)
    # Common contour includes the small pole as j moves outward.
    tar=sum(alpha)-weight
    coeff=residue.at(tar);answer=extract(coeff,alpha[other[0]-3],alpha[other[1]-3],velocity)
    assert answer.d==1 and all(not any(m) for m,c in answer.n.terms())
    return str(answer.n)
def walls(j):
    out=[]
    for A in combinations(range(7),3):
        n=sum(k<3 for k in A)
        if n not in (1,2):continue
        group=[k for k in range(3,7) if (k in A)==(n==1)]
        if max(group)==j:out.append(A)
    return out
if __name__=='__main__':
    j=int(sys.argv[1]);A=tuple(map(int,sys.argv[2]));higher=int(sys.argv[3])
    assert A in walls(j)
    print(factor(A,j,(2+higher,0,0,1),higher),flush=True)

