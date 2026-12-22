"""Five-leg cochain fixed by its determinant block and the exact twisted CE equations."""
from itertools import combinations, permutations, product
from math import prod
import numpy as np

UNIT=np.eye(5,dtype=int)
def parity(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
PERMS={n:[(p,parity(p)) for p in permutations(range(n))] for n in (4,5)}
def determinants(cols):
    return sum(s*prod(col[...,p[j]] for j,col in enumerate(cols)) for p,s in PERMS[len(cols)])
def cofactor(cols):
    return np.stack([determinants([*cols,e]) for e in UNIT],axis=-1)
def dot(a,b):
    return np.sum(a*b,axis=-1)
def open_quintic(h,p,vector=None):
    """Four exterior legs in order, with zero or one vector. Raw polynomial."""
    n=cofactor(h)
    nprod=[dot(n,a) for a in p]
    if vector is None:
        return sum(cofactor([h[i],p[i],h[j],p[j]])*prod(nprod[k] for k in range(4) if k not in (i,j))[...,None]
                   for i,j in combinations(range(4),2))
    forms=[i for i in range(4) if i!=vector]
    x=p[vector]
    return sum((h[t]*np.asarray(dot(p[t],x))[...,None]-p[t]*np.asarray(dot(h[t],x))[...,None])
               *prod(nprod[k] for k in forms if k!=t)[...,None] for t in forms)

def raw(hf,pf,hv,xv):
    """The normalized sector with four vectors, and candidate tensors for other sectors."""
    if len(hv)==4:
        reads=[np.stack([dot(x,k) for k in hv],axis=-1) for x in xv]
        return determinants(reads)*dot(cofactor(hv),pf[0])
    if len(hv)==2:
        return dot(open_quintic(hf+[hv[0]],pf+[xv[0]],3),xv[1])
    assert len(hv)==0 and len(hf)==5
    return dot(open_quintic(hf[:4],pf[:4]),pf[4])

def certificate():
    # Object arithmetic gives Python unbounded integer operations for products and sums.
    e=UNIT.astype(object)
    hs=[*e,-sum(e)]
    configs=list(product(range(4),repeat=6))
    ix=np.array(configs)
    signs={1:1}
    info={}
    for b in (1,3,5):
        ps=[]
        for leg,h in enumerate(hs):
            t=next(i for i in range(5) if h[i])
            js=[i for i in range(5) if i!=t]
            bs=[e[j] if leg<b else h[t]*e[j]-h[j]*e[t] for j in js]
            ps.append(np.array(bs,dtype=object)[ix[:,leg]])
        hf,hv=hs[:b],hs[b:]
        a,x=ps[:b],ps[b:]
        dv=np.zeros(len(ix),dtype=object)
        df=np.zeros(len(ix),dtype=object)
        for i,j in combinations(range(len(hv)),2):
            keep=[k for k in range(len(hv)) if k not in (i,j)]
            y=dot(x[i],hv[j])[:,None]*x[j]-dot(x[j],hv[i])[:,None]*x[i]
            dv+=(-1)**(i+j-1)*raw(hf,a,[hv[i]+hv[j]]+[hv[k] for k in keep],[y]+[x[k] for k in keep])
        for i in range(b):
            for j in range(len(hv)):
                h=hf.copy();p=a.copy()
                h[i]=hf[i]+hv[j];p[i]=dot(x[j],hf[i])[:,None]*a[i]-dot(x[j],a[i])[:,None]*hf[i]
                dv+=(-1)**j*raw(h,p,hv[:j]+hv[j+1:],x[:j]+x[j+1:])
        for i,j in combinations(range(b),2):
            keep=[k for k in range(b) if k not in (i,j)]
            z=cofactor([hf[i],a[i],hf[j],a[j]])
            df+=raw([hf[k] for k in keep],[a[k] for k in keep],[hf[i]+hf[j]]+hv,[z]+x)
        if b==1:
            assert not dv.any()
        else:
            sg=[s for s in (1,-1) if not (s*dv+signs[b-2]*df).any()]
            assert len(sg)==1 and np.count_nonzero(df)
            signs[b]=sg[0]
        info[b]=dict(raw_dv_nonzero=int(np.count_nonzero(dv)),raw_df_nonzero=int(np.count_nonzero(df)),coordinates=len(ix),sign=signs[b])
        print('quintic exact CE',b,info[b],flush=True)
    return info
if __name__=='__main__':
    certificate()

def symmetry_certificate():
    # Rank-four momenta represent the dense orbit at five legs. Four testers span each slot.
    e=UNIT.astype(object); hs=[*e[:4],-sum(e[:4])]
    ix=np.array(list(product(range(4),repeat=5)));stats={}
    for b in (1,3,5):
        pol=[]
        for i,h in enumerate(hs):
            k=next(a for a in range(5) if h[a])
            jjs=[a for a in range(5) if a!=k]
            pp=[e[j] if i<b else h[k]*e[j]-h[j]*e[k] for j in jjs]
            pol.append(np.array(pp,dtype=object)[ix[:,i]])
        def evaluate(ordr,ps):
            return raw([hs[i] for i in ordr[:b]],[ps[i] for i in ordr[:b]],[hs[i] for i in ordr[b:]],[ps[i] for i in ordr[b:]])
        orig=list(range(5));ref=evaluate(orig,pol)
        count=0
        for i in range(4):
            if i==b-1:continue
            perm=orig.copy();perm[i],perm[i+1]=perm[i+1],perm[i]
            assert not (evaluate(perm,pol)-(1 if i<b else -1)*ref).any()
            count+=len(ix)
        for i in range(b):
            ps=pol.copy();ps[i]=np.broadcast_to(hs[i],(len(ix),5))
            assert not evaluate(orig,ps).any()
        stats[b]=dict(permutation_coordinates=count,gauge_coordinates=b*len(ix))
        print('quintic graded symmetry/gauge',b,stats[b],flush=True)
    return stats
