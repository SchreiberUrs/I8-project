"""One-flavour sign-kernel compression for a rank-three massless 11D scattering specialization."""
import numpy as np
from itertools import combinations
from math import comb
from time import monotonic
import sys,json
def frame(n,seed):
    if seed<0:
        j=np.arange(n);k=np.arange(1,(n+1)//2)[:,None]
        modes=np.stack([np.cos(2*np.pi*k*j/n),np.sin(2*np.pi*k*j/n)],axis=1).reshape(-1,n).T
        ix=[int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 and not sys.argv[3].startswith('--') else [0,1,2,3]
        if seed==-2:
            order=[0,2,1,3];ix=[ix[z] for z in order]
        X=modes[:,ix]*np.sqrt(2/n);Q=np.linalg.qr(X,mode='complete')[0][:,4:];return X,Q
    rng=np.random.default_rng(seed);U=np.linalg.qr(rng.standard_normal((n,n)))[0];return U[:,:4],U[:,4:]
def basis(X,Q):
    n=len(X);Z=(X[:,::2]+1j*X[:,1::2])/np.sqrt(2);B=np.column_stack((Z,Q));E=[]
    for r in range(n-3):
        cr=np.asarray(list(combinations(range(n),r+2)));ci=np.asarray([(0,1)+tuple(i+2 for i in u) for u in combinations(range(n-4),r)])
        b=np.linalg.det(B[cr[:,None,:,None],ci[None,:,None,:]])
        assert np.max(abs(b.conj().T@b-np.eye(len(ci))))<1e-10
        E.append((np.sum(2**cr,axis=1),b))
    return E
def measure(n,seed):
    E=basis(*frame(n,seed));D=np.arange(1,2**(n-1));sg=np.asarray([(-1)**i.bit_count() for i in range(2**n)])
    vals=np.zeros(len(D))
    for m,b in E:
        w=sg[D[:,None]&m];C=b.conj().T[None,:,:]@(w[:,:,None]*b[None,:,:]);z=np.max(abs(np.linalg.eigvalsh(C)),axis=1);vals=np.maximum(vals,z)
    return vals
if __name__=='__main__':
    n=int(sys.argv[1])
    for seed in map(int,sys.argv[2].split(',')):
        z=measure(n,seed)
        print(n,seed,'overlap eighth sum',np.sum(z**8),'largest',max(z),'sums powers',[(i,round(sum(z**i),6)) for i in (4,6,8,10,12,16)],flush=True)

