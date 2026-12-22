"""Bott diagonal terms of the Schur resolution for horizontal normal coefficients."""
from collections import Counter
from functools import cache
from itertools import product
from math import prod
from A0020_fourdim import parts,zc,read
from A0013_angular_transfer import controls
@cache
def character(lam,cycles):
    if not cycles:return int(sum(lam)==0)
    h=len(lam);e=tuple(lam[i]+h-1-i for i in range(h));k=cycles[0];v=0
    for j,b in enumerate(e):
        t=b-k
        if t<0 or t in e:continue
        f=sorted(e[:j]+(t,)+e[j+1:],reverse=True)
        sh=tuple(a-h+1+i for i,a in enumerate(f))
        v+=(-1)**sum(t<a<b for a in e)*character(sh,cycles[1:])
    return v
@cache
def krons(alpha):
    size=sum(alpha);tr=tuple(sum(a>=j for a in alpha) for j in range(1,max(alpha,default=0)+1))
    b2=[(size-i,i) for i in range(size//2+1)];cs=list(parts(size))
    from math import factorial
    fac=factorial(size);w=[fac//zc(c)*character(tr,c) for c in cs];out=[]
    for L in b2:
        for R in b2:
            tot=sum(v*character(L,c)*character(R,c) for v,c in zip(w,cs))
            assert not tot%fac
            if tot:out.append((L,R,tot//fac))
    return out
@cache
def schur_steps(theta):
    out=[]
    for alpha in product(*(range(min(4,v)+1) for v in theta)):
        if any(a<b for a,b in zip(alpha,alpha[1:])):continue
        co=tuple(v for v in alpha if v)
        for L,R,z in krons(co):out.append((sum(co),co,L,R,z))
    return out
@cache
def bott(n,mu,lo,hi,L,R):
    w=(hi-R[1],hi-R[0],*mu,lo+L[0],lo+L[1])
    e=tuple(x+n-1-i for i,x in enumerate(w))
    if len(set(e))<n:return None
    deg=sum(a<b for i,b in enumerate(e) for a in e[:i])
    if deg!=sum(L):return None
    gamma=tuple(x-n+1+i for i,x in enumerate(sorted(e,reverse=True)))
    assert sum(gamma)==4*n
    return gamma
def standardize(gamma):
    n=len(gamma);d=gamma[0]-gamma[-1];m=4-gamma[-1];sg=gamma[-1]
    sh=tuple(x-gamma[-1] for x in gamma)
    if 2*m>d:
        sh=tuple(d-x for x in sh[::-1]);m=d-m;sg+=d
    assert m>=0
    return (n,m,sh),sg%2
@cache
def decomposition(n,j,m,mu,nu):
    k=n-5;rr=nu[0] if nu else 0
    if k<=0:return ()
    padded=nu+(0,)*(k-len(nu));theta=tuple(rr-v for v in reversed(padded) if rr>v)
    A=m+4;B=16-j-m
    out=[]
    for stage,alpha,L,R,z in schur_steps(theta):
        g=bott(n,mu,8-A+2*rr,B-2*rr,L,R)
        if g is not None:
            (n0,mm,sh),sign=standardize(g)
            out.append((mm,sh,(sign+rr)%2,theta,alpha,z))
    return tuple(out)
def safe(n,nu):
    if n<6:return not nu
    if n<=8:return True
    # A rank-two totally isotropic span with exactly one zero spinor pair
    # has codimension seven. Six remaining presentation steps give depth one.
    return (nu[0] if nu else 0)-(nu[1] if len(nu)>1 else 0)<=1
def all_cases():
    for n,j,m,mu in read()[0]:
        if n<=5 and j:continue
        if 2*m==12-j and mu<tuple(8-u for u in reversed(mu)):continue
        for p in parts(j):
            nu=p[::-1]
            if len(nu)>n-5 and nu:continue
            yield n,j,m,mu,nu
def main():
    from pathlib import Path
    import sys,json
    from time import perf_counter
    st=perf_counter();shapes=set();cases=Counter();num=Counter();big={}
    for n,j,m,mu,nu in all_cases():
        if j==0:continue
        if not safe(n,nu) and 'all' not in sys.argv:continue
        g=max(0,(nu[0] if nu else 0)-(nu[1] if len(nu)>1 else 0)-1)
        co=((nu[0]-g,)+nu[1:]) if nu and g else nu
        z=decomposition(n,j,m,mu,nu)+decomposition(n,j,m,mu,co)
        cases[n]+=1;num[n]+=bool(z)
        for mm,sh,sg,th,al,c in z:shapes.add((n,mm,sh))
    for n,mm,sh in shapes:
        k=str(n)+','+str(mm);big[k]=max(big.get(k,0),sh[0])
    print(json.dumps(dict(shapes=[[n,m,list(sh)] for n,m,sh in sorted(shapes)],widths=big,considered=cases,
        nonempty=num,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
