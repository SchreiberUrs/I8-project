#!/usr/bin/env python3
"""G4b audit: Spin(11)-invariant multiplicities in C_d (x) Lambda^k(theta), C_d = V(d*omega_5) (Cartan cone, degree d),
theta in the 32-dim spinor S. A16/NOTE-A-0016-4 quotes 0,1,0 at (d,k)=(5,17),(6,16),(7,15).
mult of trivial in V(lam) (x) Lambda^k S = mult of V(lam) in Lambda^k S (B5 reps self-dual)
 = sum_{w in W(B5)} det(w) * m_k( w(lam+rho) - rho )   (Brauer-Klimyk/Racah), m_k = weight multiplicity of Lambda^k S.
Weights in doubled units. m_k computed exactly by meet-in-the-middle over the 32 spinor weights."""
import itertools, numpy as np
W=np.array(list(itertools.product([1,-1],repeat=5)))   # doubled spinor weights
A=W[W[:,0]==1]; B=W[W[:,0]==-1]
BASE=64; OFF=32
def enum(G):
    n=len(G); sizes=[]; sums=[]
    masks=np.arange(1<<n)
    bits=((masks[:,None]>>np.arange(n))&1)
    sizes=bits.sum(1); sums=bits@G
    return sizes,sums
def key(size,sums):
    k=size.astype(np.int64)
    for i in range(5): k=k*BASE+(sums[...,i]+OFF)
    return k
sa,ua=enum(A); sb,ub=enum(B)
kb=key(sb,ub); ukb,cnt=np.unique(kb,return_counts=True)
def mk(k,mu):
    need_size=k-sa
    need=mu[None,:]-ua
    ok=(need_size>=0)&(need_size<=16)&(np.abs(need)<=16).all(1)
    kk=key(need_size[ok],need[ok])
    pos=np.searchsorted(ukb,kk); pos[pos>=len(ukb)]=0
    hit=ukb[pos]==kk
    return int(cnt[pos[hit]].sum())
rho=np.array([9,7,5,3,1])
def mult(d,k):
    lam=np.array([d]*5)
    v=lam+rho
    tot=0
    for perm in itertools.permutations(range(5)):
        sgnp=np.linalg.det(np.eye(5)[list(perm)])
        for signs in itertools.product([1,-1],repeat=5):
            wv=np.array(signs)*v[list(perm)]
            mu=wv-rho
            if np.abs(mu).max()>16: continue
            m=mk(k,mu)
            if m: tot+=int(round(sgnp))*int(np.prod(signs))*m
    return tot
# sanity: Lambda^1 S = S = V(w5): mult of V(w5) in Lambda^1 S must be 1; mult of trivial in Lambda^0 = 1
print("sanity mult V(w5) in Lambda^1 S:", mult(1,1), "; trivial in Lambda^0:", mult(0,0))
def mult_l(lam2,k):
    v=np.array(lam2)+rho; tot=0
    for perm in itertools.permutations(range(5)):
        sgnp=int(round(np.linalg.det(np.eye(5)[list(perm)])))
        for signs in itertools.product([1,-1],repeat=5):
            mu=np.array(signs)*v[list(perm)]-rho
            if np.abs(mu).max()>16: continue
            m=mk(k,mu)
            if m: tot+=sgnp*int(np.prod(signs))*m
    return tot
# Lambda^2 S = 1 + 165 + 330 (Spin(11)): trivial, V(omega_3)=(1,1,1,0,0), V(omega_4)=(1,1,1,1,0); V(2 omega_5) absent
print("sanity Lambda^2 S: trivial",mult_l([0]*5,2),", 3-form",mult_l([2,2,2,0,0],2),", 4-form",mult_l([2,2,2,2,0],2),", V(2w5)",mult_l([2]*5,2))
for (d,k) in [(5,17),(6,16),(7,15)]:
    print(f"(d,k)=({d},{k}): invariant multiplicity in C_{d} (x) Lambda^{k} theta =", mult(d,k))
