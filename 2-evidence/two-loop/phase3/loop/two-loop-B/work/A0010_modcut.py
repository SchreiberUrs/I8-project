"""All on-shell 5D pair cuts for a 3210 differentiated external probe.
Corrected Plucker rows incorporate the exceptional rank-one soft frames.
"""
import A0010_modjet as F
from itertools import combinations,product,permutations
from functools import cache
import numpy as np
J=np.array([[0,1],[-1,0]],dtype=object);JL=np.kron(np.eye(6,dtype=int),J)
O=np.kron(np.eye(2,dtype=int),J);AB=list(combinations(range(4),2));alpha={3:3,4:0,5:1,6:2}
def four(l,r):return np.array([[l[0],0],[l[1],0],[0,r[0]],[0,r[1]]],dtype=object)
def mass(a,b):
    # Pair Pfaffian = determinant of the four concatenated spin columns.
    return sum((-1)**(sum(ix)-1)*(a[ix[0],0]*a[ix[1],1]-a[ix[0],1]*a[ix[1],0])*(b[k,0]*b[l,1]-b[k,1]*b[l,0]) for ix in AB for k,l in [tuple(j for j in range(4) if j not in ix)])
def frame(j,i,spin,theta,xi,rs,direction=(2,3,-1,4)):
    soft=i>=3;others=[k for k in range(3,7) if k!=j]
    shape=(spin-2,)+tuple(alpha[k]+3*int(i==k) for k in others)
    F.setring(shape);sc={j:F.var(0),**{k:F.var(h) for h,k in enumerate(others,1)}};t=sc[j];s=sc[i] if soft else F.const(1)
    # Inputs listed in low/high/mid/small order. xi_low may be zero.
    src=[four((u,1),r) for u,r in zip(xi,rs)]
    base=[four((1,0),r) for r in ((1,0),(0,1),(-1,-1))]+[a.copy() for a in src]
    for k,q in enumerate(src,3):
        for h in (0,1):base[h][:,0]-=q[:,0]*(sc[k]*rs[k-3][h])
        base[k][:,1]=q[:,1]*sc[k]
    v,w=(src[j-3]@np.array([[1,0],[theta,1]],dtype=object)).T
    u=np.array(direction,dtype=object);a=v@O;idx=next(i for i,g in enumerate(a) if g);u[idx]-=F.const(a@u)/a[idx]
    refs=None
    for ref in ((0,1),(1,2),(2,0)):
        vec=[];co=[]
        for h in ref:
            p,q=base[h].T;x,y=v@O@p,v@O@q;vec.append(q*x-p*y);co.append((x,y))
        try:cc=F.solve3(np.column_stack((*vec,v)),-u)
        except ValueError:continue
        refs=ref;break
    if refs is None:raise ValueError('no hard compensator')
    shifts=[0*b for b in base]
    for h,c,xy in zip(refs,cc,co):shifts[h]=np.outer(v,xy)*c
    def at(k,z):return base[k]+shifts[k]*(t*z)
    def em(z):return src[i-3] if soft else at(i,z)
    m=mass(np.column_stack((v,w)),em(0));slope=mass(np.column_stack((v,w+u)),em(1))-m
    if not F.h(m) or not F.h(slope):raise ValueError('degenerate physical or angular pole')
    z=-F.const(m)/slope;bi=em(z);_,k0,k1=F.solve3(np.column_stack((v,bi)),w+u*z)
    if soft and not F.h(k1):raise ValueError('rank-one emitter chart')
    g=np.array([[k0,-1/k1],[k1,0]] if soft or not F.h(k0) else [[k0,0],[k1,1/k0]],dtype=object)
    aa,c=(bi@g).T
    keep=[k for k in range(7) if k not in (j,i)]
    L=np.column_stack((aa,c*s-v*t,*[x for k in keep for x in at(k,z).T]))
    assert not np.any(L@JL@L.T)
    R,K=F.dar(L,JL);dest=np.column_stack((JL@L.T,K))
    def row(k,idx,double=False):
        cub=0;raw=np.zeros(12,dtype=object)
        if k==j:
            # Highest tester at j contributes three/four (1,0) charged
            # rows in the aligned frame, after scaling by t per charged row.
            w=idx if double else 0;cub=int(w==0);raw[w]=1
        elif k==i:
            if double and soft:
                p,q=(int(idx==0),int(idx==1))
            else:
                p,q=g[idx]
                if soft and idx==0:p=p*s;q=q*s*s
            cub=-p;raw[1]=q
        else:raw[2+2*keep.index(k)+idx]=1
        return np.concatenate(([cub],raw@dest))
    return L,R,row,-(v@O@c)**2/m,s
def minors(j,i,row,s,words):
    # Strip three joint hard probes first. Their pivot columns belong to the
    # common cubic-plus-delta block, so a single signed determinant suffices.
    hc=np.array([row(k,int(k==2)) for k in range(3)],dtype=object)
    red,p=F.reduce(hc,5)
    if len(p)!=3:raise ValueError('hard contraction deficient')
    fac=F.det3(hc[:,p])*(-1)**sum(v-k for k,v in enumerate(p))
    keep=[k for k in range(9) if k not in p]
    ids={};vs=[]
    def addrow(key):
        if key not in ids:
            rr=row(*key);ids[key]=len(vs);vs.append((rr-rr[p]@red)[keep])
        return ids[key]
    tuples=[];weights=[]
    for word in words:
        out=[]
        for k in range(3,7):
            m=(word>>(2*(k-3)))&3
            for a in (0,1):
                if m>>a&1:out.append(addrow((k,a,k in (j,i) and m==3)))
        assert len(out)==4;tuples.append(out)
        w=(word>>(2*(i-3)))&3 if i>=3 else -1
        weights.append(fac*s if w in (0,3) else fac)
    v=F.pack(np.array(vs,dtype=object));ids=np.array(tuples,dtype=int)
    cols=np.array([[0,1,2+a,2+b] for a,b in AB],dtype=int)
    ans=None
    for a,b in combinations(range(4),2):
        c,d=[n for n in range(4) if n not in (a,b)]
        def minor(r,k,h,l):
            return (F.mul(v[:,ids[:,r,None],cols[None,:,h]],v[:,ids[:,k,None],cols[None,:,l]])-
                    F.mul(v[:,ids[:,r,None],cols[None,:,l]],v[:,ids[:,k,None],cols[None,:,h]]))%F.P
        m=F.mul(minor(0,1,a,b),minor(2,3,c,d))*(-1)**(a+b-1)
        ans=m if ans is None else ans+m
    return F.mul(ans%F.P,F.pack(np.array(weights,dtype=object))[:,:,None])

