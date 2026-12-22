"""Independent Ricci-density normalization of the Einstein cubic and free right moment checks."""
from collections import defaultdict
from fractions import Fraction as Q
import sys
import numpy as np
import hard_junctions as hj
B,r,axes=hj.B,hj.r,hj.axes
eta=np.eye(11,dtype=np.int64)[[r.dual(i) for i in range(11)]]

def subsets(s):
    return [i for i in range(4) if not i&~s]

def levi(p,h):
    return np.einsum("i,kj->kij",p,h)+np.einsum("j,ki->kij",p,h)-np.einsum("k,ij->kij",p,h)

def ricci(pA,pB,HA,HB,Y):
    pY=-pA-pB
    pp=[np.zeros(11,dtype=np.int64),eta@pB,eta@pY,eta@(pB+pY)]
    gB,gY=eta@HB@eta,eta@Y@eta
    I=[eta,-HB,-Y,HB@eta@Y+Y@eta@HB]
    ll=[None,levi(pp[1],gB),levi(pp[2],gY)]
    C=[np.zeros((11,)*3,dtype=np.int64)]
    Ric=[np.zeros((11,11),dtype=np.int64)]
    for s in (1,2,3):
        C.append(sum(np.einsum("ka,aij->kij",I[s^i],ll[i]) for i in (1,2) if i&s))
        a=2*(np.einsum("k,kij->ij",pp[s],C[s])-np.einsum("j,kik->ij",pp[s],C[s]))
        for t in subsets(s):
            if t and t!=s:
                a+=np.einsum("kkd,dij->ij",C[t],C[s^t])-np.einsum("kjd,dik->ij",C[t],C[s^t])
        assert np.array_equal(a,a.T);Ric.append(a)
    J=[sum(I[t]@Ric[s^t] for t in subsets(s)) for s in range(4)]
    G=[sum(2*J[t]@I[s^t]-np.trace(J[t])*I[s^t] for t in subsets(s)) for s in range(4)]
    scaled=2*G[3]+np.trace(eta@HB)*G[2]+np.trace(eta@Y)*G[1]
    return -Q(int(np.sum((eta@HA@eta)*scaled)),2)

def ehverify():
    Z=hj.ehkernel();rng=np.random.default_rng(6697)
    for _ in range(6):
        p=rng.integers(-3,4,size=(2,11),dtype=np.int64);p[:,5:10]=0
        h=rng.integers(-2,3,size=(3,11,11),dtype=np.int64);h+=h.transpose(0,2,1).copy()
        H=[{B.sym(i,j):int(X[i,j]) for i in range(11) for j in range(i,11)} for X in h]
        def prod(x,k):return int(np.prod([x[i] for i in k],dtype=np.int64))
        from hard_rigid_moments import keys
        ka={k:prod(p[0],k) for k in keys+[ (10,10) ]}
        kb={k:prod(p[1],k) for k in keys+[ (10,10) ]}
        ans=sum(c*H[0][a]*H[1][b]*H[2][v]*ka[l]*kb[rr] for (a,b,v,l,rr),c in Z.items())
        assert ans==ricci(*p,*h),(ans,ricci(*p,*h))
    print("six generic off-shell signed Einstein cubics agree with the varied Ricci density",flush=True)

def checkports(A):
    H=hj.metric(A);count=0
    for key in [()]+[(i,) for i in axes]:
        Delta=defaultdict(int);C=defaultdict(int)
        for ax in axes:
            k=tuple(sorted(key+(ax,)))
            if k==(10,10):continue
            for (src,v),row in H.items():
                if v!=k:continue
                i,j=B.sym_indices(src)
                # Twice H.p - p tr H.
                if j==r.dual(ax):
                    for m,b in row.items():Delta[m,i]+=2*b
                if i!=j and i==r.dual(ax):
                    for m,b in row.items():Delta[m,j]+=2*b
                if i==r.dual(j):
                    for m,b in row.items():Delta[m,ax]-=(1+int(i!=j))*b
            for (src,v),row in A.items():
                if v!=k or src<0:continue
                f,sg=B.lowered(src)
                for u,sc in B.interior(ax,B.items(f)):
                    for m,b in row.items():C[m,u]+=sg*sc*b
        assert not r.clean(Delta) and not r.clean(C),(key,len(r.clean(Delta)),len(r.clean(C)))
        count+=len(Delta)+len(C)
    return count

def main():
    ehverify()
    A,d=hj.moments("hard-first-rigid-moments.json","hard_rigid_moments.py")
    print("A metric and form right defect coordinates",checkports(A),flush=True)
    if "--both" in sys.argv:
        M,d=hj.moments("hard-first-mixed-metric.json","hard_mixed_metric_moments.py")
        print("B metric right defect coordinates",checkports(M),flush=True)
if __name__=="__main__":main()
