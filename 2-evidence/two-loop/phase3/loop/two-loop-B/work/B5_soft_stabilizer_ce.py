"""Exact orbital cohomology with the actual pure stabilizer algebra as coefficient."""
from itertools import combinations,combinations_with_replacement,product,permutations
from functools import cache
from collections import defaultdict,Counter
from math import prod
import numpy as np
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
from B5_soft_clifford_modules import w,ct,Z,eye,rr,inv,P
g1=[w[i]@Z for i in range(3)];g2=[w[i]@w[j] for i,j in combinations(range(3),2)]
N=g1+g2
gl=[w[i]@ct[j] for i,j in product(range(3),repeat=2) if i!=j]+[w[0]@ct[0]-w[1]@ct[1],w[1]@ct[1]-w[2]@ct[2]]
K=gl+N
unit=np.eye(3,dtype=np.int64)
nw=np.array([*unit,*[unit[i]+unit[j] for i,j in combinations(range(3),2)]])
kw=np.array([*[unit[i]-unit[j] for i,j in product(range(3),repeat=2) if i!=j],[0,0,0],[0,0,0],*nw])
def brackets(basis):
    C=np.column_stack([x.ravel() for x in basis]);_,js,rs=rr(C,P);assert len(js)==len(basis)
    back=inv(C[rs]);out=[]
    for z in N:
        b=np.column_stack([(z@x-x@z).ravel() for x in basis])
        a=(back@b[rs]+P//2)%P-P//2
        assert np.array_equal(C@a,b);out.append(a)
    return np.array(out)
NA=brackets(N);KA=brackets(K)
def rep(s,exchange):
    if s==0:return np.zeros((1,3),np.int64),np.zeros((6,1,1),np.int64)
    if s==1:return kw,KA
    assert s==2
    pairs=list(combinations_with_replacement(range(14),2) if exchange==1 else combinations(range(14),2) if exchange==-1 else product(range(14),repeat=2))
    ids={x:i for i,x in enumerate(pairs)};A=np.zeros((6,len(pairs),len(pairs)),np.int64)
    for j,t in enumerate(pairs):
        for h,v in enumerate(t):
            for o in range(6):
                for k in np.flatnonzero(KA[o,:,v]):
                    u=list(t);u[h]=k;sg=1
                    if exchange:
                        if exchange<0 and u[0]==u[1]:continue
                        if u[0]>u[1]:u=u[::-1];sg=exchange
                    A[o,ids[tuple(u)],j]+=sg*KA[o,k,v]
    return np.array([kw[i]+kw[j] for i,j in pairs]),A
def ordw(t,mw):
    n=mw.shape[0];sets=list(combinations(range(6),t))
    wt=[tuple(y-sum((nw[j] for j in u),np.zeros(3,np.int64))) for u in sets for y in mw]
    groups=defaultdict(list)
    for i,k in enumerate(wt):groups[k].append(i)
    return sets,groups
def diff(t,mw,A):
    sets,grp=ordw(t,mw);up,gr2=ordw(t+1,mw);n=len(mw);ix={s:i for i,s in enumerate(sets)}
    rr0=[];cc=[];vv=[]
    for j,u in enumerate(up):
        for h,o in enumerate(u):
            s=u[:h]+u[h+1:];r,c=np.nonzero(A[o])
            rr0.extend((j*n+r).tolist());cc.extend((ix[s]*n+c).tolist());vv.extend(((-1)**h*A[o,r,c]).tolist())
        for h,k in combinations(range(len(u)),2):
            for v in np.flatnonzero(NA[u[h],:,u[k]]):
                rest=[u[a] for a in range(len(u)) if a not in (h,k)]
                if v in rest:continue
                sg=(-1)**(h+k+sum(v>x for x in rest));s=tuple(sorted([v]+rest))
                rr0.extend(range(j*n,(j+1)*n));cc.extend(range(ix[s]*n,(ix[s]+1)*n));vv.extend([sg*int(NA[u[h],v,u[k]])]*n)
    rr0,cc,vv=map(np.asarray,(rr0,cc,vv))
    sizes={};mats={}
    for k,ids in grp.items():
        js=gr2.get(k,[]);F=np.zeros((len(js),len(ids)),np.int64)
        if len(vv) and js:
            a={v:i for i,v in enumerate(js)};b={v:i for i,v in enumerate(ids)}
            keep=np.isin(cc,ids);np.add.at(F,([a[v] for v in rr0[keep]],[b[v] for v in cc[keep]]),vv[keep])
        sizes[k]=fmpz_mat(F.tolist()).rank() if F.size else 0
        mats[k]=F
    return sizes,mats
@cache
def character(s,exchange=0):
    mw,A=rep(s,exchange);last={};prev={};result=[]
    for t in range(7):
        sets,g=ordw(t,mw);r,M=diff(t,mw,A)
        for k,mat in M.items():
            if k in prev:assert not np.any(mat@prev[k])
        wc={k:len(v)-r.get(k,0)-last.get(k,0) for k,v in g.items()}
        assert all(i>=0 for i in wc.values())
        ws={}
        for k in wc:
            if k!=tuple(sorted(k,reverse=True)):continue
            rho=(2,1,0);v=0
            for p in permutations(rho):
                w=tuple(x+y-z for x,y,z in zip(k,rho,p))
                v+=(-1)**sum(x<y for h,x in enumerate(p) for y in p[h+1:])*wc.get(w,0)
            assert v>=0
            if v:ws[k]=v
        result.append(ws);last=r;prev=M
    return result
if __name__=='__main__':
    from rank_two_scalar_edge import bott_table
    c=character(0);check=[{} for _ in range(7)]
    for i,_,mu in bott_table():check[i][tuple((x-y)//2 for x,y in zip(mu,(5,3,1)))]=1
    assert c==check
    for s,ex in [(1,0),(2,1),(2,-1)]:
        C=character(s,ex);print('coefficient',s,ex,'irrep counts',list(map(len,C)),flush=True)
