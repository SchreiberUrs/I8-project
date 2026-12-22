"""Exact integral cycle-index convolution for the full weight-twenty contact count."""
from array import array
from collections import Counter,defaultdict
from functools import cache
from itertools import product
from math import factorial,comb,prod
import json,numpy as np
import five_ward_extension as B
N=32
parts=[t for i in range(0,N+1,2) for t in B.types(i)]
index={t:i for i,t in enumerate(parts)}
degrees=np.array(list(map(sum,parts)))
def make_splits():
    ia=array('i');ib=array('i');cc=array('q');starts=[];blocks=[]
    last=0
    for h,t in enumerate(parts):
        if h and degrees[h]!=degrees[h-1]:
            blocks.append((last,h,np.array(ia),np.array(ib),np.array(cc),np.array(starts)))
            ia=array('i');ib=array('i');cc=array('q');starts=[];last=h
        starts.append(len(ia));ds=tuple(Counter(t).items())
        for counts in product(*(range(m+1) for d,m in ds)):
            if sum(d*k for (d,m),k in zip(ds,counts))%2:continue
            a=tuple(e for (d,m),k in zip(ds,counts) for e in [d]*k)
            b=tuple(e for (d,m),k in zip(ds,counts) for e in [d]*(m-k))
            ia.append(index[a]);ib.append(index[b]);cc.append(prod(comb(m,k) for (d,m),k in zip(ds,counts)))
    blocks.append((last,len(parts),np.array(ia),np.array(ib),np.array(cc),np.array(starts)))
    return blocks
@cache
def syminv(t):
    v={0:1}
    for d in t:
        u=defaultdict(int)
        for k,x in v.items():u[k+d]+=x;u[k-d]+=x
        v=u
    return v.get(0,0)-v.get(2,0)
@cache
def leg(d):
    return np.array([d**len(t)*syminv(tuple(k//d for k in t)) if all(k%d==0 for k in t) else 0 for t in parts],dtype=object)
def invL(t):
    return prod(sum((-d)**k*factorial(m)//(2**k*factorial(k)*factorial(m-2*k)) for k in range(m//2+1) if d%2==0 or 2*k==m) for d,m in Counter(t).items())
@cache
def cycle(cs):
    if not cs:return np.array([invL(t) for t in parts],dtype=object)
    out=np.zeros(len(parts),dtype=object);a=cycle(cs[:-1]);b=leg(cs[-1])
    for i,j,ai,bi,coef,ix in blocks:
        out[i:j]=np.add.reduceat(a[ai]*b[bi]*coef,ix)
    return out
def main():
    global blocks
    blocks=make_splits();cs=list(B.types(6));print('integral convolutions prepared',sum(len(z[2]) for z in blocks),flush=True)
    v=np.array([cycle(c) for c in cs],dtype=object)
    print('completed cycle integrals',flush=True)
    @cache
    def dim(lam,k):
        n=sum(lam);idx=np.flatnonzero(degrees==n)
        cats=np.array([B.sym_char(lam,parts[i])*(factorial(n)//B.z(parts[i])) for i in idx],dtype=object)
        nums=v[:,idx]@cats;assert all(x%factorial(n)==0 for x in nums)
        tr=[int(x//factorial(n)) for x in nums]
        vv=sum(720//B.z(c)*x*B.ext_std(c,k) for c,x in zip(cs,tr))
        assert vv%720==0;return vv//720
    out=[]
    for nu in [(0,0),(4,0),(1,1),(2,2),(3,3),(4,4)]:
        rows=[]
        for k in range(6):
            a=0
            for q in range(nu[0],(12-k)//2+1):
                p=12-k-q;l=tuple(x for x in (p,p,q,q)+nu if x)
                a+=dim(l,k)
            rows.append(a)
        n=sum((-1)**k*x for k,x in enumerate(rows))
        out.append(dict(nu=nu,ordinary_koszul=rows,ordinary_euler=n))
        print(nu,rows,'dimension',n,flush=True)
    (B.root/'five-contact-dimensions-20-exact.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main()
