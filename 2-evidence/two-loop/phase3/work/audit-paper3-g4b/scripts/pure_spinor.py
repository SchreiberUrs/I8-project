#!/usr/bin/env python3
"""G4b audit, independent check of A16 finite free model and Cartan-trace dimension statements.
(1) Build Euclidean Cliff(11) on C^32 from Pauli matrices, find the antisymmetric C with C*gamma_a symmetric,
    form the 11 pure-spinor quadrics lambda^T C gamma_a lambda.
(2) Restrict to a random 9-plane mod p (p = 1 mod 4, i -> sqrt(-1)) and compute the full Hilbert function of
    F_p[x1..x9]/(11 quadrics) by a small presentation (V (x) A_d modulo commutation and quadric relations).
    Check Gorenstein: perfect pairing A_k x A_{7-k} -> A_7.
(3) Weyl dimension of V(d*omega_5) for so(11) (coordinate ring of the Cartan subcone, Borel-Weil) and the
    Serre-duality symmetry P(-d-10) = -P(d) (canonical module C(-10)).
Requires numpy (stage 1 only, floats used only to locate C, which is then rounded and checked exactly)."""
import sys, random, itertools
from fractions import Fraction as Fr
import numpy as np
SEED=int(sys.argv[1]) if len(sys.argv)>1 else 20261120
P=1000000009            # prime, P % 4 == 1
assert P%4==1
# ---------- (1) Clifford algebra ----------
s1=np.array([[0,1],[1,0]],dtype=complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.array([[1,0],[0,-1]],dtype=complex); I2=np.eye(2)
def kron(*ms):
    out=np.array([[1]],dtype=complex)
    for m in ms: out=np.kron(out,m)
    return out
G=[]
for k in range(5):
    pre=[s3]*k; post=[I2]*(4-k)
    G.append(kron(*pre,s1,*post)); G.append(kron(*pre,s2,*post))
G.append(kron(*[s3]*5))
for a in range(11):
    for b in range(11):
        ac=G[a]@G[b]+G[b]@G[a]
        assert np.allclose(ac, 2*np.eye(32)*(a==b))
# find C: C^T=-C, (C G_a)^T = C G_a.  Solve linear system for vec(C) over C.
n=32
rowsM=[]
def E(i,j):
    m=np.zeros((n,n),dtype=complex); m[i,j]=1; return m
# unknown C as vector of n*n; constraint matrices
basis=[(i,j) for i in range(n) for j in range(n)]
A=[]
# C + C^T = 0
Cs=np.zeros((n*n,n*n),dtype=complex)
idx=lambda i,j:i*n+j
cons=[]
for i in range(n):
    for j in range(n):
        v=np.zeros(n*n,dtype=complex); v[idx(i,j)]+=1; v[idx(j,i)]+=1; cons.append(v)
for g in G:
    # (C g)_{ij} - (C g)_{ji} = sum_k C_{ik} g_{kj} - C_{jk} g_{ki}
    for i in range(n):
        for j in range(i+1,n):
            v=np.zeros(n*n,dtype=complex)
            for k in range(n):
                v[idx(i,k)]+=g[k,j]; v[idx(j,k)]-=g[k,i]
            cons.append(v)
M=np.array(cons)
u,sv,vh=np.linalg.svd(M)
null=vh[np.abs(np.concatenate([sv,np.zeros(vh.shape[0]-len(sv))]))<1e-9]
assert null.shape[0]==1, null.shape
c=null[0]; c=c/c[np.argmax(np.abs(c))]
C=c.reshape(n,n)
Cr=np.round(C.real)+1j*np.round(C.imag)
assert np.allclose(C,Cr); C=Cr
assert np.allclose(C,-C.T)
S=[C@g for g in G]
for s in S: assert np.allclose(s,s.T)
# Cgamma_{ab} symmetric too (55 in Sym^2), C gamma_{abc} antisymmetric (165 in Lambda^2) -- sanity
assert np.allclose(C@G[0]@G[1], (C@G[0]@G[1]).T)
assert np.allclose(C@G[0]@G[1]@G[2], -(C@G[0]@G[1]@G[2]).T)
# convert to F_P with i -> sqrt(-1)
def sqrtm1(p):
    for g in range(2,1000):
        x=pow(g,(p-1)//4,p)
        if x*x%p==p-1: return x
I_P=sqrtm1(P)
def toP(z):
    re=int(round(z.real)); im=int(round(z.imag)); return (re+im*I_P)%P
SP=[[[toP(s[i,j]) for j in range(n)] for i in range(n)] for s in S]
# ---------- (2) random 9-plane and Hilbert function ----------
rng=random.Random(SEED)
m=9
Mpl=[[rng.randrange(P) for _ in range(m)] for _ in range(n)]
def matmul(X,Y):
    return [[sum(X[i][k]*Y[k][j] for k in range(len(Y)))%P for j in range(len(Y[0]))] for i in range(len(X))]
MT=[list(r) for r in zip(*Mpl)]
Aq=[matmul(matmul(MT,s),Mpl) for s in SP]   # 9x9 symmetric matrices, q_a(x)=x^T A_a x
def rref_rank(rows, ncols):
    """row reduce list of rows (lists mod P); return (rank, pivot_cols, reduced rows)."""
    rows=[r[:] for r in rows if any(r)]
    piv=[]; R=[]
    for r in rows:
        # reduce r by existing
        for (pc,pr) in zip(piv,R):
            if r[pc]:
                f=r[pc]; r=[(x-f*y)%P for x,y in zip(r,pr)]
        nz=next((k for k,x in enumerate(r) if x),None)
        if nz is None: continue
        inv=pow(r[nz],P-2,P); r=[x*inv%P for x in r]
        # eliminate from previous
        for t in range(len(R)):
            if R[t][nz]:
                f=R[t][nz]; R[t]=[(x-f*y)%P for x,y in zip(R[t],r)]
        piv.append(nz); R.append(r)
    return len(R),piv,R
# A_0 = <1>, A_1 = V with mu_j^(0)(1) = e_j
dims=[1,m]
# mu[d][j] : matrix dims[d+1] x dims[d] giving x_j * (basis of A_d) in basis of A_{d+1}; store as list of columns
mu=[[ [[1 if i==j else 0] for i in range(m)] for j in range(m)]]  # mu[0][j] is m x 1
def apply(Mj, vec):   # Mj: rows x cols matrix (list of rows), vec length cols
    return [sum(Mj[i][k]*vec[k] for k in range(len(vec)))%P for i in range(len(Mj))]
maxdeg=10
for d in range(1,maxdeg):
    nd=dims[d]; nprev=dims[d-1]
    ncols=m*nd                      # V (x) A_d, index (i, b) -> i*nd + b
    rels=[]
    for b in range(nprev):
        e=[0]*nprev; e[b]=1
        xb=[apply(mu[d-1][j],e) for j in range(m)]   # x_j * b in A_d
        for i in range(m):
            for j in range(i+1,m):
                r=[0]*ncols
                for t in range(nd):
                    r[i*nd+t]=(r[i*nd+t]+xb[j][t])%P
                    r[j*nd+t]=(r[j*nd+t]-xb[i][t])%P
                rels.append(r)
        for a in range(11):
            r=[0]*ncols
            for i in range(m):
                # l_i^a b = sum_j A[i][j] x_j b
                for j in range(m):
                    co=Aq[a][i][j]
                    if co:
                        for t in range(nd):
                            if xb[j][t]: r[i*nd+t]=(r[i*nd+t]+co*xb[j][t])%P
            rels.append(r)
    rk,piv,R=rref_rank(rels,ncols)
    nonpiv=[k for k in range(ncols) if k not in set(piv)]
    nnext=len(nonpiv)
    dims.append(nnext)
    # projection pi: V(x)A_d -> A_{d+1}: for column k: if nonpiv -> unit vector; if pivot -> -(row entries on nonpiv)
    pos={k:t for t,k in enumerate(nonpiv)}
    pivrow={pc:R[t] for t,pc in enumerate(piv)}
    def proj(k):
        v=[0]*nnext
        if k in pos: v[pos[k]]=1
        else:
            row=pivrow[k]
            for kk,t in pos.items():
                if row[kk]: v[t]=(-row[kk])%P
        return v
    mus=[]
    for j in range(m):
        cols=[proj(j*nd+b) for b in range(nd)]   # image of x_j (x) b
        mus.append([[cols[b][t] for b in range(nd)] for t in range(nnext)] if nnext else [])
    mu.append(mus)
    # record monomial label of basis of A_{d+1}
    if nnext==0: break
print("Hilbert function of F_p[x1..x9]/(11 restricted quadrics):", dims)
expected=[1,9,34,66,66,34,9,1,0]
print("matches A16 (1,9,34,66,66,34,9,1) and A_8=0:", dims[:9]==expected)
# Gorenstein check: socle of degree 7 and perfect pairing A_k x A_{7-k} -> A_7
# basis monomials: reconstruct words for each basis vector as x_j * (basis of lower) from nonpivot structure is lost;
# instead test pairing using multiplication by all degree-(7-k) words in the x_j (spans A_{7-k}).
def words(k):
    return list(itertools.combinations_with_replacement(range(m),k))
ok=True
for k in range(0,8):
    if k>7: break
    W=words(7-k)
    # matrix: rows = basis of A_k, cols = words w; entry = x_w * e_b in A_7 (A_7 is 1-dim)
    mat=[]
    for b in range(dims[k]):
        e=[0]*dims[k]; e[b]=1
        row=[]
        for w in W:
            v=e; deg=k
            for j in w:
                v=apply(mu[deg][j],v); deg+=1
            row.append(v[0])
        mat.append(row)
    rk=rref_rank(mat,len(W))[0]
    ok &= (rk==dims[k])
    print(f"pairing A_{k} x A_{7-k} -> A_7: rank {rk} of {dims[k]}")
print("Gorenstein (perfect pairing, socle degree 7):", ok)
# ---------- (3) Weyl dimension for so(11), highest weight d*omega_5 ----------
def dim_B5(lam):
    rho=[Fr(9,2),Fr(7,2),Fr(5,2),Fr(3,2),Fr(1,2)]
    num=Fr(1); den=Fr(1)
    pos=[]
    for i in range(5):
        for j in range(i+1,5):
            v=[0]*5; v[i]=1; v[j]=-1; pos.append(v)
            v=[0]*5; v[i]=1; v[j]=1; pos.append(v)
        v=[0]*5; v[i]=1; pos.append(v)
    for al in pos:
        num*=sum((l+r)*a for l,r,a in zip(lam,rho,al)); den*=sum(r*a for r,a in zip(rho,al))
    return num/den
Pd=lambda d: dim_B5([Fr(d,2)]*5)
print("dim V(d w5), d=0..7:", [int(Pd(d)) for d in range(8)])
print("dim C_6 = dim V(6 w5) =", Pd(6), "(A16 quotes 674817):", Pd(6)==674817)
print("Serre duality P(-d-10) = -P(d) for d=0..12:", all(Pd(-d-10)==-Pd(d) for d in range(13)))
print("zeros of P at d=-1..-9 (a-invariant -10):", all(Pd(-d)==0 for d in range(1,10)))
