"""Exact SL5 character ledger for the pure supported momentum-Koszul page."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb,prod
from pathlib import Path
import json,sys
import numpy as np
from B5_pure_window import rows
zero=(0,0,0,0,0)
one={zero:1}
powers=np.array([128**i for i in range(5)],dtype='int64')
rho=np.array((4,3,2,1,0),dtype='int64')
def norm(x):return tuple(int(z-x[-1]) for z in x)
def dual(x):return norm(tuple(-a for a in reversed(x)))
def ext(p):return norm((1,)*p+(0,)*(5-p))
def dim(l):return prod(l[i]-l[j]+j-i for i in range(5) for j in range(i+1,5))//288
@cache
def gt(l):
    if len(l)==1:return {(l[0],):1}
    out=Counter()
    for m in product(*(range(l[i+1],l[i]+1) for i in range(len(l)-1))):
        k=sum(l)-sum(m)
        for w,c in gt(m).items():out[w+(k,)]+=c
    return dict(out)
@cache
def weights(l):
    arr=gt(l);assert sum(arr.values())==dim(l)
    return np.array(list(arr),dtype='int64'),np.array(list(arr.values()),dtype='int64')
def accum(dest,source,s=1):
    for k,v in source.items():
        dest[k]=dest.get(k,0)+s*v
        if not dest[k]:del dest[k]
    return dest
def times(a,l,h=1):
    if not a:return {}
    if l==zero:return a
    aa=np.array(list(a),dtype='int64')+rho;av=np.array(list(a.values()),dtype='int64')
    ws,vs=weights(l)
    assert int(max(abs(v) for v in a.values()))*len(a)*dim(l)<2**62
    out=Counter()
    step=max(1,120000//len(ws))
    for i in range(0,len(aa),step):
        mat=(aa[i:i+step,None,:]+h*ws[None,:,:]).reshape(-1,5)
        vals=(av[i:i+step,None]*vs[None,:]).reshape(-1)
        for j in range(5):
            for k in range(j+1,5):
                vals[mat[:,j]<mat[:,k]]*=-1
                vals[mat[:,j]==mat[:,k]]=0
        keep=vals!=0
        if not keep.any():continue
        mat=np.sort(mat[keep],axis=1)[:,::-1]-rho
        mat-=mat[:,-1:].copy()
        assert mat.max()<128 and mat.min()>=0
        keys=mat@powers
        uniq,inv=np.unique(keys,return_inverse=True)
        counts=np.zeros(len(uniq),dtype='int64');np.add.at(counts,inv,vals[keep])
        for k,z in zip(uniq,counts):
            if z:out[int(k)]+=int(z)
    return {tuple((k//128**j)%128 for j in range(5)):v for k,v in out.items() if v}
def divided(z,n):
    assert all(v>0 and v%n==0 for v in z.values())
    return {k:v//n for k,v in z.items()}
@cache
def power_product(first,ops):
    if not ops:return {first:1}
    l,n,negative=ops[-1]
    if not n:return power_product(first,ops[:-1])
    out={}
    for h in range(1,n+1):
        prev=ops[:-1]+((l,n-h,negative),) if n>h else ops[:-1]
        accum(out,times(power_product(first,prev),l,h),(-1)**((h-1)*negative))
    return divided(out,n)
def factors(first,*items):
    return power_product(first,tuple((l,n,int(e)) for l,n,e in items if n))
def bos(r):return dual((2+r,1,0,0,0))
def ferm(r):return (3+r,2+r,2+r,2+r,0)
@cache
def raw(b,f,r):
    if min(b,f,r)<0:return {}
    if b+f==0:return one if r==0 else {}
    usef=b==0
    n=f if usef else b;out={}
    for h in range(1,n+1):
        for j in range(r//h+1):
            v=raw(b if usef else b-h,f-h if usef else f,r-h*j)
            accum(out,times(v,ferm(j) if usef else bos(j),h),(-1)**((h-1)*usef))
    return divided(out,n)
@cache
def lowtor(p,b,f):
    k=b+f;s=p-k;out={}
    if s<0:return {}
    if not k:return {ext(p):1}
    for bb in range(min(b,s//2)+1):
        for ff in range(min(f,s-2*bb)+1):
            first=ext(s-2*bb-ff)
            z=factors(first,(dual(ext(2)),b-bb,True),((2,1,1,1,0),f-ff,False),(ext(1),ff,False))
            accum(out,z,(-1)**(bb+ff))
    assert all(v>0 for v in out.values())
    return out
@cache
def tangential(p,b,f,r):
    if p<5:return lowtor(p,b,f) if r==0 else {}
    out={}
    for j in range(min(5,r)+1):accum(out,times(raw(b,f,r-j),ext(5-j)),(-1)**j)
    if 0<r<=5:accum(out,lowtor(5-r,b,f),(-1)**(r+1))
    assert all(v>0 for v in out.values()),(p,b,f,r)
    return out
@cache
def geometric(ce,x,y,u):
    return factors(dual(ce),(ext(3),u,False),(ext(2),x,False),(ext(1),y,False))
def ledger(t):
    result=[]
    data=rows(t)
    for ix,(i,j,ce,p,x,y,b,f,r,u) in enumerate(data):
        a=tangential(p,b,f,r)
        if not a:continue
        z=geometric(ce,x,y,u)
        count=sum(v*z.get(k,0) for k,v in a.items())
        if count:result.append(dict(i=i,j=j,ce=ce,p=p,x=x,y=y,b=b,f=f,r=r,u=u,multiplicity=count))
        if ix%100==0:print('row',ix,'of',len(data),'surviving',len(result),flush=True)
    print(t,len(result),sum(v['multiplicity'] for v in result),flush=True)
    return result
if __name__=='__main__':
    for t in map(int,sys.argv[1:] or ['12']):
        rec=ledger(t)
        dest=Path(__file__).with_name('B5-pure-page-'+str(t)+'.json')
        dest.write_text(json.dumps(rec,indent=1),encoding='utf8')
