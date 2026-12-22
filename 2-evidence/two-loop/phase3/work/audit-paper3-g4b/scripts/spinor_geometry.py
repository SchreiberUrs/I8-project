#!/usr/bin/env python3
"""G4b audit: numerical geometry of the 11D pure-spinor cone (A16 cone/normal statements).
Find generic points on {lambda^T C gamma_a lambda = 0} (complex) by Gauss-Newton from random starts; check
 - tangent dimension 23 (Jacobian of the 11 quadrics has rank 9),
 - bivector B_ab = lambda^T C gamma_ab lambda is decomposable and isotropic (point of OGr(2,11)), and the map
   lambda -> B has rank 16 on the 23-dim tangent space (affine cone over the 15-dim OGr(2,11)),
 - at a Cartan point (B=0) the Cartan cone {gamma_a, gamma_ab quadrics} has tangent dimension 16 (codim 7 in the cone)."""
import numpy as np
rng=np.random.default_rng(11)
s1=np.array([[0,1],[1,0]],dtype=complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1,-1]).astype(complex); I2=np.eye(2)
def kron(*ms):
    o=np.array([[1]],dtype=complex)
    for m in ms: o=np.kron(o,m)
    return o
G=[]
for k in range(5):
    G.append(kron(*[s3]*k,s1,*[I2]*(4-k))); G.append(kron(*[s3]*k,s2,*[I2]*(4-k)))
G.append(kron(*[s3]*5))
# charge conjugation: product of the 'imaginary symmetric' structure; find numerically as in pure_spinor.py
n=32
cons=[]
idx=lambda i,j:i*n+j
for i in range(n):
    for j in range(n):
        v=np.zeros(n*n,dtype=complex); v[idx(i,j)]+=1; v[idx(j,i)]+=1; cons.append(v)
for g in G:
    for i in range(n):
        for j in range(i+1,n):
            v=np.zeros(n*n,dtype=complex)
            for k in range(n): v[idx(i,k)]+=g[k,j]; v[idx(j,k)]-=g[k,i]
            cons.append(v)
_,sv,vh=np.linalg.svd(np.array(cons)); C=vh[-1].reshape(n,n)
S=[C@g for g in G]
S2=[C@G[a]@G[b] for a in range(11) for b in range(a+1,11)]
def F(l,Qs): return np.array([l@Q@l for Q in Qs])
def J(l,Qs): return np.array([2*(Q@l) for Q in Qs])   # Q symmetric
def solve(Qs,l):
    for it in range(200):
        f=F(l,Qs)
        if np.linalg.norm(f)<1e-13: break
        Jm=J(l,Qs); dl=np.linalg.lstsq(Jm,-f,rcond=None)[0]; l=l+dl
    return l, np.linalg.norm(F(l,Qs))
def rank(M,tol=1e-8):
    s=np.linalg.svd(M,compute_uv=False); return int((s>tol*s[0]).sum())
for trial in range(3):
    l0=rng.normal(size=32)+1j*rng.normal(size=32)
    l,res=solve(S,l0)
    Jm=J(l,S); rJ=rank(Jm)
    Bm=np.array([[l@(C@G[a]@G[b])@l if a!=b else 0 for b in range(11)] for a in range(11)])
    rB=rank(Bm)
    # isotropy of the 2-plane spanned by B: B^T B (with Euclidean complex bilinear form) should vanish
    iso=np.linalg.norm(Bm@Bm)/np.linalg.norm(Bm)**2
    # rank of d(lambda -> B) on tangent space ker Jm
    _,s_,vh_=np.linalg.svd(Jm); T=vh_[rJ:].conj().T    # 32 x 23 tangent basis
    dB=np.array([2*(Q@l) for Q in S2])                  # 55 x 32
    print(f"trial {trial}: residual {res:.1e}, tangent dim {32-rJ}, rank B_ab {rB}, |B.B|/|B|^2 {iso:.1e}, rank dB|tangent {rank(dB@T)}")
# Cartan point
l0=rng.normal(size=32)+1j*rng.normal(size=32)
l,res=solve(S+S2,l0)
rJc=rank(J(l,S+S2)); rJ=rank(J(l,S))
print(f"Cartan point: residual {res:.1e}; Cartan-cone tangent dim {32-rJc} (expect 16); pure-spinor Jacobian rank there {rJ}")
