"""Signed first-jet coefficient modules on the three-span residual frame."""
from itertools import product
from collections import defaultdict
import B5_fourspan_lowering as L
E=L.E;P=E.P
nu=(2,1,1)
def change(v,eps,perm):
    out={}
    for key,c in v.items():
        seq=[];s=c
        for mask in key:
            bits=[i for i in range(6) if mask>>i&1];z=[]
            for i in bits:
                j=i%3;b=i//3
                if eps[j]<0:s*=(-1)**b;b^=1
                z.append(perm[j]+3*b)
            s*=(-1)**sum(a>b for k,a in enumerate(z) for b in z[k+1:])
            seq.append(sum(1<<j for j in z))
        E.add(out,tuple(seq),s)
    return out
def gen(v,cells):
    out={}
    for key,c in v.items():
        for j,m in enumerate(key):
            for a,b,s in cells:
                g=E.move(m,a,b)
                if g:E.add(out,key[:j]+(g[0],)+key[j+1:],s*c*g[1])
    return out
def data():
    h=L.module(nu,nu)[0][1];heads=[change(h,(1,-1,-1),(0,1,2)),change(h,(-1,1,1),(2,0,1))]
    bs=[];hist=[]
    for v in heads:
        q=[(v,())];piv={}
        for u,wd in q:
            if L.pivot(u,piv):
                bs.append(u);hist.append(wd)
                for i in (0,1):q.append((L.lower_t(u,i),wd+(i,)))
        assert len(piv)==10
    return bs,hist
def kernel(b,fn):
    rows={}
    for i,x in enumerate(b):
        for k,c in fn(x).items():rows.setdefault(k,{})[i]=c
    return E.reduce(rows.values(),len(b))
S=tuple((i+3,i,1) for i in range(3))+tuple((i,i+3,-1) for i in range(3))
def run():
    bs,wd=data()
    ker=kernel(bs,lambda x:gen(x,S))
    print('two GL3 summands S-nullity',len(ker),ker,flush=True)
if __name__=='__main__':run()
