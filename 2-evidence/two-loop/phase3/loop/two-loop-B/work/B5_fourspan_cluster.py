"""Joint four-plane evaluation for a block of five-plane label types."""
from functools import cache
from itertools import product
import json,random,sys
import numpy as np
import B5_fourspan_mixed as M
from geometric_trace_map import rr
L=M.L;F=M.F;P=M.P
@cache
def blocks(w,order):
    mats=[L.coeff_matrix(v,w,low=True) for v in order]
    masks=sorted(set().union(*(m for _,m,_ in mats)))
    ids={k:i for i,k in enumerate(masks)};big=[]
    for bs,m,a in mats:
        b=np.zeros((len(masks),a.shape[1]),np.int64)
        if m:b[[ids[k] for k in m]]=a
        big.append(b)
    return [b for b,_,_ in mats],big
def projections(w,prior,group):
    order=tuple(prior+group);basis,big=blocks(w,order)
    widths=[a.shape[1] for a in big];cut=sum(widths[:len(prior)])
    if sum(widths)==cut:return 0,{}
    mat=np.column_stack(big);R,cs,_=rr(mat,P)
    r=sum(i<cut for i in cs);R=R[r:len(cs)]
    splits=np.cumsum([0]+widths)
    ret={}
    for i in range(len(prior),len(order)):
        bs=basis[i];nu=order[i];out=[]
        if not bs:continue
        for row in R[:,splits[i]:splits[i+1]]:
            adj=[]
            for col in row.reshape(-1,len(bs)):
                z={}
                for b,x in zip(bs,col):
                    if x:
                        for k,v in b.items():L.E.add(z,k,int(x)*v)
                adj.append(z)
            out.append(adj)
        ret[nu]=out
    return len(R),ret
def weights(group):
    return sorted({w for w in product(range(-4,5),repeat=3) if w[0]>=w[1]>=w[2] and sum(w)%4==0 and any(L.valid(n,w) for n in group)},key=lambda w:(-sum(map(abs,w)),-sum(w),w))
def estimate(prior,group):
    for w in weights(group):
        n,m=projections(w,prior,group)
        print(w,n,[sum(bool(z) for row in m.get(k,[]) for z in row) for k in group],flush=True)
if __name__=='__main__':
    estimate(M.order[:5],M.order[5:8])
