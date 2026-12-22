"""Bott/Koszul obstruction bounds for the five-plane determinant restriction."""
from functools import cache
from fractions import Fraction as Q
from itertools import permutations
from math import factorial,prod
from collections import Counter
from pathlib import Path
import json
from four_flag_dimension import types

root=Path(__file__).resolve().parent
N=16
def product(a,b):
    v=Counter()
    for s,x in a.items():
        for t,y in b.items():
            if sum(s)+sum(t)<=N:
                v[tuple(sorted(s+t))]+=x*y
    return {k:v0 for k,v0 in v.items() if v0}
def z(t):
    return prod(i**n*factorial(n) for i,n in Counter(t).items())
@cache
def h(n):
    return {t:Q(1,z(t)) for t in types(n)} if n>=0 else {}
@cache
def legs(d):
    v=Counter()
    for i in range(N//(2*d)+1):
        for s,c in product(h(i),h(i)).items():v[tuple(d*j for j in s)]+=c
        for s,c in product(h(i-1),h(i+1)).items():v[tuple(d*j for j in s)]-=c
    return {s:c for s,c in v.items() if c}
@cache
def inverse_littlewood():
    v={():1}
    for i in range(1,N//2+1):
        for u,sg in [((i,i),-1),((2*i,),1)]:
            v=product(v,{u*j:Q(sg,2*i)**j/factorial(j) for j in range(N//(2*i)+1)})
    return v
@cache
def sym_char(lam,t):
    if not t:return int(not sum(lam))
    # Remove the last cycle by sliding one beta number by its length.
    l=len(lam);beta=[x+l-i-1 for i,x in enumerate(lam)];d=t[-1];ans=0
    for i,a in enumerate(beta):
        b=a-d
        if b<0 or b in beta:continue
        q=sorted([b if j==i else x for j,x in enumerate(beta)],reverse=True)
        mu=tuple(x-l+j+1 for j,x in enumerate(q))
        ans+=(-1)**sum(b<x<a for x in beta)*sym_char(mu,t[:-1])
    return ans
@cache
def character_input(cs):
    a=inverse_littlewood()
    for d in cs:a=product(a,legs(d))
    return a
@cache
def little_trace(lam,cs):
    v=sum(c*sym_char(lam,t) for t,c in character_input(cs).items() if sum(t)==sum(lam))
    assert int(v)==v
    return int(v)
def ext_std(cs,k):
    v=[1]+[0]*k
    for d in cs:
        v=[a+((-1)**(d-1)*v[i-d] if i>=d else 0) for i,a in enumerate(v)]
    return sum((-1)**(k-i)*a for i,a in enumerate(v))
def bound(lam,k,twist):
    records=[];acc=0
    assert sum(lam)<=N
    for cs in types(6):
        c=little_trace(tuple(i for i in lam if i),cs)
        chi=ext_std(cs,k)*(-1)**((6-len(cs))*twist)
        records.append(dict(cycles=cs,little_trace=c,koszul_with_twist=chi))
        acc+=720//z(cs)*c*chi
    assert acc%720==0 and acc>=0
    return acc//720,records
def bott(lam):
    y=[v+6-i for i,v in enumerate(lam)]
    if 0 in y or len(set(map(abs,y)))<6:return None
    degree=sum(a<0 for a in y)+sum((a<b)+(a+b<0) for i,a in enumerate(y) for b in y[i+1:])
    return degree,tuple(z-6+i for i,z in enumerate(sorted(map(abs,y),reverse=True)))
def main():
    global N
    N=22
    assert all(little_trace((1,1),cs)==cs.count(1)-1 and little_trace((2,),cs)==0 for cs in types(6))
    records=[]
    for nu in [(0,0),(4,0),(1,1),(2,2),(3,3),(4,4)]:
        for k in range(6):
            # q=-3,-4 singular. q<=-5 has length at least seven.
            for q in range(-2,(7-k)//2+1):
                p=7-k-q
                value=bott((p,p,q,q)+nu)
                if not value or value[0]!=k+1:continue
                j,lam=value
                n,chars=bound(lam,k,1)
                records.append(dict(nu=nu,k=k,p=p,q=q,j=j,lambda_sp12=lam,dimension=n,classes=chars))
                print('nu',nu,'k',k,'Sp12',lam,'invariant upper bound',n,flush=True)
    (root/'five-ward-extension.json').write_text(json.dumps(records,indent=1))
    rows=[]
    for nu in [(0,0),(4,0),(1,1),(2,2),(3,3),(4,4)]:
        for q in range(-2,4):
            per=[]
            for k in range(6):
                p=7-k-q
                full=bott((p,p,q,q)+nu) if p>=q else None
                if full and 0<full[0]<=6:per.append((k,p,full))
            if not per:continue
            j=per[0][-1][0];tau=per[0][-1][1][2:]
            for k in range(6):
                p=7-k-q
                v=bott((p,p)+tau)
                assert v is None or v[0]==0
                want=next((u[1] for h,_,u in per if h==k),None)
                assert (v[1] if v else None)==want
            rows.append(dict(nu=nu,q=q,j=j,tail=tau,terms=per))
    (root/'five-ward-bott-filtration.json').write_text(json.dumps(rows,indent=1))
if __name__=='__main__':main()
