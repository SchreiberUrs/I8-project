"""Test the first Hamiltonian variation of the complete regular double-Poisson locus."""
from double_poisson_slice import raw,sample_rows
from clebsch_jet_probe import np,hc,inds,pairs,dual,sgn,cuts
from clebsch_upper_projection import Projection,pivots,gz,pf
from shear_dag import evaluate
from functools import cache
from itertools import product
from math import prod,factorial
from time import monotonic
import sys
P=1009
ONLY_DEGREE=0
B=sorted((a for a in product(range(9),repeat=4) if sum(a)<=8),key=lambda w:(sum(w),w))
N=sum(sum(a)<=6 for a in B);N7=sum(sum(a)<=7 for a in B);ix={a:j for j,a in enumerate(B)}
fac=np.array([prod(factorial(v) for v in a) for a in B],np.int64);ifac=np.array([pow(int(k),-1,P) for k in fac],np.int64)
I,J,C=np.array([(i,j,ix[tuple(x+y for x,y in zip(a,b))]) for i,a in enumerate(B[:N]) for j,b in enumerate(B[:N]) if sum(a)+sum(b)<=6],np.int64).T
@cache
def maps(d):
    return [ix[tuple(h.count(i) for i in range(4))] for h in inds(d)]
def mul(a,b):return np.bincount(C,weights=a[I]*b[J],minlength=N).astype(np.int64)%P
@cache
def diff(n,axis):
    U=[];W=[]
    for a in B[:n]:
        t=list(a);t[axis]+=1;U.append(ix[tuple(t)]);W.append(t[axis])
    return np.array(U,np.int64),np.array(W,np.int64)
def deriv(a,j,n):
    u,w=diff(n,j);return a[u]*w%P
def first(R,offset):
    n=len(R[0]);D=[np.zeros((2,n,len(inds(d)),6),np.int64) for d in range(7)]
    for d,r in enumerate(R):D[d][0]=np.asarray(r%P,np.int64)
    for i in range(n):
        H=np.random.default_rng(18899+139*(offset+i)).integers(-3,4,len(B));H[:15]=0
        if ONLY_DEGREE:H[[sum(a)!=ONLY_DEGREE for a in B]]=0
        Z=[(1 if j<2 else -1)*deriv(H,(j+2)%4,N7)%P for j in range(4)]
        dz=[[deriv(z,j,N) for j in range(4)] for z in Z];v=np.zeros((4,4,N7),np.int64)
        for d in range(7):
            k=maps(d)
            for j,(a,b) in enumerate(pairs):
                v[a,b,k]=D[d][0,i,:,dual[j]]*int(sgn[j])*ifac[k]%P;v[b,a,k]=-v[a,b,k]%P
        for j,(a,b) in enumerate(pairs):
            l=sum(mul(Z[h][:N],deriv(v[a,b],h,N))+mul(dz[h][a],v[h,b])+mul(dz[h][b],v[a,h]) for h in range(4))%P
            for d in range(7):
                k=maps(d);D[d][1,i,:,dual[j]]=l[k]*fac[k]*int(sgn[j])%P
    return D
def check(D):
    for d in range(7):
        # V02+V13=0 for the fixed symplectic bracket, including the first variation.
        assert not np.any((D[d][1,:,:,dual[1]]*sgn[1]+D[d][1,:,:,dual[4]]*sgn[4])%P)
        for k,I in enumerate(inds(d)):
            z=np.zeros(D[0].shape[1],np.int64)
            for A,B,m in cuts(I):
                a=D[len(A)][0,:,inds(len(A)).index(A)];b=D[len(B)][1,:,inds(len(B)).index(B)]
                z+=m*(a*b[:,dual]*sgn).sum(axis=1)
            assert not np.any(z%P)
def run(n,save):
    st=monotonic();pr=Projection(P);out=[];Y=[];star=np.array([pf(v,P) for v in gz('local-data')['particular']],np.int64)
    for i in range(0,n,12):
        d=first(raw(sample_rows(min(12,n-i),i)),i)
        if i==0:check(d)
        a,y=evaluate(d);assert np.array_equal(80*(a@star%P)%P,y)
        out.append(a);Y.append(y*pow(80,-1,P)%P)
    out=np.concatenate(out,axis=1);Y=np.concatenate(Y,axis=1)
    for A,y,tag in ((out[0],Y[0],'base'),(out[1],Y[1],'first'),(out.reshape(-1,787),Y.ravel(),'both')):
        b,u=pr.project(A);z=pivots(np.column_stack((b,u,y)),P)[0]
        print(tag,len(A),'raw',len(pivots(A,P)[0]),'incl source',len(z),'separates',430 in z,'elapsed',round(monotonic()-st,1),flush=True)
    if save:np.savez_compressed(hc.HERE/'double-poisson-first-variation.npz',binary=out.astype(np.uint16),source=Y.astype(np.uint16))
if __name__=='__main__':
    ds=[int(q) for q in sys.argv[2:] if q.isdigit()] or [0]
    for d in ds:
        ONLY_DEGREE=d;print('Hamiltonian homogeneous degree',d,flush=True)
        run(int(sys.argv[1]),'--save' in sys.argv and not d)



