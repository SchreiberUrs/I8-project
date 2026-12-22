"""The charged Ward-volume map on all bilinear trace tests and all sixth-charge covectors."""
from clebsch_killing_volume import actions,spinors,MASK,hc,rr,positive,RHO,flat,can
from metric_free_charged_lift import free
from charged_variable_lift import small_rref
from fractions import Fraction as Q
from itertools import product
from functools import cache
from random import Random
from time import monotonic
import numpy as np,json,sys
P=1013;D=100
def cov(v):return tuple(int(i==v) for i in range(4))
@cache
def phase(leg,key):
    # Fixed rational product-dual projections on the hard supermultiplets.
    num=leg+2
    for x in key:num=num*97+int(x)+1
    rng=Random(721+num)
    return np.array([rng.randrange(P) for j in range(D)],np.int64)
def reduce(x):
    a=Q(x);return a.numerator*pow(a.denominator,-1,P)%P
def projected(images,leg):
    out=np.zeros((len(images),D),np.int64)
    for m,z in enumerate(images):
        for k,v in z.items():out[m]+=reduce(v)*phase(leg,k)
    return out%P
def rank(A):
    a=np.array(A,np.int64).copy()%P;i=0;p=[]
    for j in range(a.shape[1]):
        if i==len(a):break
        hits=np.flatnonzero(a[i:,j])
        if not len(hits):continue
        k=i+hits[0];a[[i,k]]=a[[k,i]];a[i]=a[i]*pow(int(a[i,j]),-1,P)%P
        for k in range(len(a)):
            if k!=i and a[k,j]:a[k]=(a[k]-a[k,j]*a[i])%P
        p.append(j);i+=1
    return i,p,a
def lookup(tar,other,tag):
    st=monotonic();eta=tuple(x+y for x,y in zip(tar,other));E=spinors(eta);M=255
    block=[];labels=[];par=np.array([m.bit_count()%2 for m in range(256)],np.int64)
    signs=np.array([(-1)**sum((m>>i&1)*(not (m>>j&1)) for i in range(8) for j in range(i+1,8)) for m in range(256)],np.int64)
    for o in (0,1):
        kb,ks=hc.geom()[8+o],hc.geom()[9-o];A=[]
        for u in range(4):
            cb=positive(o,cov(u),(0,0,0,0));A.append(projected(actions(kb,(0,({},cb)),E),o))
        for v in range(4):
            for j,th in enumerate([cov(0),cov(1),tar,other]):
                h,c=free(o,cov(v),th,tar)
                h={(i,j):h.get(tuple(sorted((i,j))),0) for i in range(11) for j in range(11) if h.get(tuple(sorted((i,j))),0)}
                BB=projected(actions(ks,(0,(h,c)),E),1-o)[::-1]
                for u in range(4):
                    s=signs*(1-2*par if o else 1)
                    row=np.sum((s[:,None]*A[u])*BB,axis=0)%P
                    if j<2:
                        labels.append((o,u,v,j));block.append(row)
                    else:assert not np.any(row),('Ward-null theta',j,o,u,v)
    rk,piv,_=rank(block);print('lifted-volume projection at',tag,'individual and joint ranks',rank(block[:32])[0],rank(block[32:])[0],rk,'elapsed',round(monotonic()-st,2),flush=True)
    # Per orientation, theta(H) selects the normalized strict bottom trace.
    strict=np.zeros((len(block),32),np.int64)
    for i,(o,u,v,j) in enumerate(labels):strict[i,16*o+4*u+v]=(4,2)[j]
    print('rank after both strict matrices adjoined',rank(np.column_stack((block,strict)))[0],flush=True)
    return labels,np.asarray(block),strict
if __name__=='__main__':lookup(RHO[0],RHO[1],'rho1+rho2')

