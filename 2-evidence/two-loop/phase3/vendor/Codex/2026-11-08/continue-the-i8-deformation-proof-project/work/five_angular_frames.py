"""Four-plane frames and their one-normal five-plane jets, with a symplectic residual chart."""
import numpy as np
from math import prod
from itertools import combinations,permutations
from functools import cache
import three_dimensional_trace as H
J2=np.array([[0,1],[-1,0]],dtype=np.int64)
J4=np.kron(np.eye(2,dtype=np.int64),J2)
Ji=np.kron(np.eye(6,dtype=np.int64),J2)
JR=np.block([[0*J2,np.eye(2,dtype=np.int64)],[-np.eye(2,dtype=np.int64),0*J2]])
def inverse(A,p):
    A=np.array(A,dtype=np.int64)%p;n=len(A);w=np.hstack((A,np.eye(n,dtype=np.int64)))
    for i in range(n):
        ids=np.flatnonzero(w[i:,i]);assert len(ids)
        j=i+int(ids[0]);w[[i,j]]=w[[j,i]];w[i]=w[i]*pow(int(w[i,i]),-1,p)%p
        v=w[:,i].copy();v[i]=0;w=(w-v[:,None]*w[i])%p
    return w[:,n:]
def init(seed,p):
    rng=np.random.default_rng(seed)
    A=rng.integers(-7,8,(2,6));T=rng.integers(-7,8,(2,6))
    invA=inverse(A[:,:2],p);T[:,:2]=(-invA@A[:,2:]@T[:,2:].T).T%p
    return make(A,T,rng,p)
def make(A,T,rng,p):
    invA=inverse(A[:,:2],p)
    assert not np.any(A@T.T%p)
    ai,bi=A;ac,bc=T
    k=ai*ac%p;assert np.all(k)
    f=rng.integers(-5,6,6);f[0]=-int(k[1:]@f[1:])*pow(int(k[0]),-1,p)%p
    c=np.zeros(6,dtype=np.int64);c[:2]=invA@np.array([0,k@(f*f%p)%p])%p
    U=np.zeros((3,4,12),dtype=np.int64)
    U[0,0:2,::2]=A;U[0,2:4,1::2]=T
    U[1,1,1::2]=ac*f%p;U[1,3,::2]=ai*f%p
    U[2,3,1::2]=c
    # K fixes two plus pivot indices 0,1 and two minus pivot indices 2,3.
    K=np.eye(12,dtype=np.int64)[:,[0,2,5,7]]
    P=np.zeros((6,2),dtype=np.int64);P[4:]=np.eye(2,dtype=np.int64);P[:2]=-invA@A[:,4:]%p
    N=0*P;N[4:]=np.eye(2,dtype=np.int64);N[2:4]=-inverse(T[:,2:4],p)@T[:,4:]%p
    D=np.zeros((12,4),dtype=np.int64);D[::2,:2]=P;D[1::2,2:]=N
    assert np.array_equal(D.T@Ji@D%p,JR%p) and not np.any(U[0]@D%p)
    return U,K,D
def at(ukd,t,p):
    U,K,D=ukd;L=(U[0]+t*U[1]+(t*t%p)*U[2])%p
    assert not np.any(L@Ji@L.T%p)
    Q=(D-K@inverse(L@K,p)@(L@D%p))%p
    assert not np.any(L@Q%p) and np.array_equal(Q.T@Ji@Q%p,JR%p)
    # A column of Q is a functional paired ordinarily with the coefficient label.
    # The extended rows used in Pfaffian tests must obey L J X^T=0.
    R=Q.T@Ji.T%p
    assert not np.any(L@Ji@R.T%p) and np.array_equal(R@Ji@R.T%p,JR%p)
    return L,R
def blocks(Z,p):
    a=Z[:,::2].T;b=Z[:,1::2].T
    return (a[:,:,None]*b[:,None,:]-b[:,:,None]*a[:,None,:])%p
def isotropic(seed,p):
    rng=np.random.default_rng(seed);x=rng.integers(-8,9,(2,4));v=x[0]@JR%p
    i=int(np.flatnonzero(v)[0]);x[1,i]=0;x[1,i]=-int(v@x[1])*pow(int(v[i]),-1,p)%p
    assert not np.any(x@JR@x.T%p)
    return x
def pfdual(B,p):
    # D[i,j,a,b] pairs the two-form B_i wedge B_j with a third two-form.
    D=np.zeros((6,6,6,6),dtype=np.int64)
    for u in permutations(range(6)):
        a,b,c,d,e,f=u
        if a>b or c>d or e>f:continue
        D[:,:,e,f]+=H.parity(u)*B[:,a,b,None]*B[:,c,d][None,:]
    D%=p
    return D
def generator_data(L,R,xy,p):
    Z=np.vstack((L,xy@R%p));B=blocks(Z,p);D=pfdual(B,p)
    T=np.einsum('ijab,kab->ijk',D,B)%p
    omega=np.zeros((6,6),dtype=np.int64);omega[:4,:4]=J4
    V=(B[:,None]@omega@B[None,:])%p;V=(V+V.swapaxes(0,1))%p
    C=np.einsum('ijab,klab->ijkl',D,V)%p
    # Unit pair mass is the four-row Pfaffian of p_i+p_j.
    P=B[:,:4,:4];A=P[:,None]+P[None,:]
    s=(A[:,:,0,1]*A[:,:,2,3]-A[:,:,0,2]*A[:,:,1,3]+A[:,:,0,3]*A[:,:,1,2])%p
    return T,C,s
