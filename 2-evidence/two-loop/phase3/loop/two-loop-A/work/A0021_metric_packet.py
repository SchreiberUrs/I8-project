"""Complete three-form Maxwell and de Donder diffeomorphism-ghost inverses on four hard normal metrics."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations,combinations,product
from math import lcm,prod
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_kernels import csr_matrix
from flint import fmpq_mat,fmpz_mat
from A0021_fixture import waves,eta,dual,dot
from A0021_pauli_volume import subs
from A0012_physical_kernels import dC,free,M3,M4
from A0013_angular_transfer import controls
E=np.eye(11,dtype=np.int64);N=(4,9,10);T=tuple(j for j in range(11) if j not in N)
def blade(ids):return sum(1<<i for i in ids)
def sign(ids):return (-1)**sum(x>y for i,x in enumerate(ids) for y in ids[i+1:])
def tensor(S,hs):
    # Coefficients of sqrt(det(g)/det(eta)) times the 4-form inner product.
    h0=eta[np.ix_(N,N)];hs=[(eta@h@eta)[np.ix_(N,N)] for h in hs];K=[h0.copy()];V=[Q(1)]
    for s in range(1,16):
        ix=[i for i in range(4) if s>>i&1]
        K.append(-sum(h0@hs[i]@K[s^(1<<i)] for i in ix))
        i=ix[0];r=s^(1<<i);V.append(sum(V[t]*int(np.trace(K[r^t]@hs[i])) for t in subs(r))/2)
    K=[h0@x@h0 for x in K]
    @cache
    def det(s,rows,cols):
        if not rows:return int(not s)
        return sum((-1)**j*int(K[t][rows[0],c])*det(s^t,rows[1:],cols[:j]+cols[j+1:]) for j,c in enumerate(cols) for t in subs(s))
    coeff={}
    for a,m in enumerate(M4):
        ts=tuple(i for i in T if m>>i&1);ns=tuple(i for i in N if m>>i&1);td=tuple(dual[i] for i in ts)
        for ix in combinations(N,len(ns)):
            p=blade(td+ix);j=M4.index(p);sg=sign(ts+ns)*sign(td+ix)
            val=sg*sum(V[t]*det(S^t,tuple(N.index(x) for x in ns),tuple(N.index(x) for x in ix)) for t in subs(S))
            if val:coeff[a,j]=val
    L=lcm(*(v.denominator for v in coeff.values()));M=csr_matrix(([int(v*L) for v in coeff.values()],
        ([k[0] for k in coeff],[k[1] for k in coeff])),shape=(330,330),dtype=np.int64)
    assert not (M-M.T).nnz
    return M,L
def dense(M):return fmpz_mat(M.toarray().tolist() if hasattr(M,'toarray') else M.tolist())
def Vghost(q,p,h):
    g=h@eta;r=q+p;v=g@q
    A=np.outer(v,p@eta)+dot(q,r)*g-np.outer(p,q@eta@g)
    # Directly apply the linearized flat de Donder gauge to Lie_b g for all 11 inputs.
    cols=[]
    for b in E:
        full=dot(p,b)*h+np.outer(q,g@b)+np.outer(g@b,q)
        cols.append(full@eta@r-Q(int(np.trace(full@eta)),2)*r)
    assert np.array_equal(A,np.stack(cols,axis=1))
    return A
def main():
    controls();st=perf_counter();rec,ps,hs,sp=waves(rank=8);hs=hs[:4];p=ps[:4]
    q=np.array([2,-1,1,3,2,3,1,-2,1,1,3],dtype=np.int64);moms=[q+sum((p[i] for i in range(4) if m>>i&1),start=q*0) for m in range(16)]
    mass=[dot(x,x) for x in moms];assert all(mass)
    kh=[tensor(S,hs) for S in range(16)];C=free()[0];Id={n:fmpq_mat(fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])) for n in (11,165)}
    A0=dC(q);flat=(C@A0.T@kh[0][0]@A0).toarray()
    # The exterior Koszul relation is the flat gauge completion of Maxwell.
    from A0012_physical_kernels import M3 as MS
    def wedge2(k):
        two=[blade(z) for z in combinations(range(11),2)];M=np.zeros((165,55),np.int64)
        for j,x in enumerate(two):
            for i,v in enumerate(k):
                if v and not x&(1<<i):M[MS.index(x|1<<i),j]=v*(-1)**((x% (1<<i)).bit_count())
        J=np.zeros((55,55),np.int64)
        for j,z in enumerate(combinations(range(11),2)):
            a=tuple(dual[i] for i in z);J[two.index(blade(a)),j]=sign(a)
        return M@J@M.T@C.toarray()
    assert np.array_equal(flat+wedge2(q),mass[0]*np.eye(165,dtype=np.int64))
    output={}
    for kind,n in [('Maxwell',165),('diffeomorphism_FP',11)]:
        tick=perf_counter();G=[Id[n]];V={};choices=0
        for s in range(1,16):
            Z=fmpq_mat(n,n)
            for b in subs(s):
                if not b:continue
                j=s^b
                if kind=='Maxwell':
                    m,d=kh[b];A=fmpq_mat(dense(C@dC(moms[s]).T@m@dC(moms[j])))/d
                else:
                    if b.bit_count()!=1:continue
                    i=b.bit_length()-1;A=fmpq_mat(dense(Vghost(moms[j],p[i],hs[i])))
                if A==fmpq_mat(n,n):continue
                V[j,b]=-A/mass[s];Z+=V[j,b]*G[j];choices+=1
            G.append(Z)
        # Replay all ordered partitions on two independent sources through the full 4-label move.
        ix=(0,n//3);expect=[G[-1][i,j] for j in ix for i in range(n)]
        seed=fmpq_mat([[int(i==j) for j in ix] for i in range(n)]);total=fmpq_mat(n,2);flags=0
        def flagsum(m,X):
            nonlocal total,flags
            if m==15:total+=X;flags+=1;return
            for b in subs(15^m):
                if (m,b) in V:flagsum(m|b,V[m,b]*X)
        flagsum(0,seed);assert expect==[total[i,j] for j in range(2) for i in range(n)]
        # Reversing a dressed self-adjoint Maxwell line, INCLUDING both free end propagators.
        if kind=='Maxwell':
            rev=[Id[n]];Cq=fmpq_mat(dense(C))
            for s in range(1,16):
                Z=fmpq_mat(n,n);i0=15^s
                for b in subs(s):
                    if not b:continue
                    m,d=kh[b];prev=s^b;k0=15^prev
                    A=fmpq_mat(dense(C@dC(-moms[i0]).T@m@dC(-moms[k0])))/d
                    Z-=A*rev[prev]/mass[i0]
                rev.append(Z)
            assert G[15]*Cq/mass[0]==(rev[15]*Cq/mass[15]).transpose()
        blocks=[];digest=sha256()
        for m,y in enumerate(G):
            r=y.entries();nz=[(j,str(v)) for j,v in enumerate(r) if v];digest.update(str(nz).encode());blocks.append([m,len(nz)])
        output[kind]=dict(subset_operators=blocks,compiled_nonzero_transitions=choices,literal_nonzero_flags=flags,
            coefficient_digest=digest.hexdigest(),nonzero_entries=sum(x[1] for x in blocks),seconds=perf_counter()-tick)
    print(json.dumps(dict(rank=8,loop_vector=q.tolist(),proper_inverse_masses=mass,metrics='u^2,u^2,v^2,v^2',sectors=output,
        units='Flat simple gauges. Maxwell factors include derivatives on every open and background leg through the exact four-form metric; the full diffeomorphism ghost includes Lie derivatives of each background. Normalized Green starts with identity; divide by the original free denominator and apply its numerator to obtain the physical line.',
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

