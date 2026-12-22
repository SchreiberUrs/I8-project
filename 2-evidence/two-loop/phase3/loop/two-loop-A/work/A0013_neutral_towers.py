"""Exact image towers of consecutive neutral insertions at the A12 point.
Each routed momentum is enlarged to an independent arbitrary 11-vector.
All eliminations are over the rationals by primitive integer columns.
"""
from functools import cache
from itertools import combinations
from math import gcd
from time import perf_counter
from pathlib import Path
from hashlib import sha256
import json,sys
from A0012_pauli_metric_split import pmat
from A0012_integer_jets import rawN,free,unit,np,csr,csr_matrix
from A0012_physical_kernels import M3,M4,IX3,IX4,weightsign,cs_templates,FULL,exterior,vec
from A0012_actual_cs import chart,form
from A0012_boson_response import stress,hact,trh,divergence
from A0013_angular_transfer import controls

def sparseadd(z,src,m=1):
    for i,v in src.items():
        q=z.get(i,0)+m*v
        if q:z[i]=q
        elif i in z:del z[i]

def norm(z):
    if not z:return z
    g=gcd(*z.values())
    if z[min(z)]<0:g=-g
    if g!=1:return {j:v//g for j,v in z.items()}
    return z

class Basis:
    def __init__(self):self.cols={}
    def remainder(self,v):
        while v:
            i=min(v);u=self.cols.get(i)
            if u is None:break
            a=u[i];b=v[i];g=gcd(a,b);a//=g;b//=g
            if a!=1:v={j:x*a for j,x in v.items()}
            sparseadd(v,u,-b)
            v=norm(v)
        return v
    def offer(self,v):
        v=self.remainder(v)
        if v:self.cols[min(v)]=norm(v)
    def from_mat(self,A):
        A=A.tocsc()
        for c in range(A.shape[1]):
            lo,hi=A.indptr[c:c+2]
            if hi>lo:self.offer(dict(zip(map(int,A.indices[lo:hi]),map(int,A.data[lo:hi]))))
    def mat(self,n):
        rows=[];cols=[];vals=[]
        for c,(_,z) in enumerate(sorted(self.cols.items())):
            for j,v in z.items():rows.append(j);cols.append(c);vals.append(v)
        assert max(map(abs,vals),default=0)<2**40
        return csr(rows,cols,vals,(n,len(self.cols)))
    def record(self):
        return dict(rank=len(self.cols),nnz=sum(map(len,self.cols.values())),
            digest=sha256(json.dumps(sorted((k,sorted(v.items())) for k,v in self.cols.items())).encode()).hexdigest())

def fluxes():
    def f(a,i,j):
        t=(1<<a)|(1<<(5+i))|(1<<(5+j))|(1<<9)
        return {t:1 if i<j else -1}
    gen=[f(a,i,j) for i,j in combinations(range(4),2) for a in range(4) if a not in (i,j)]
    for j in range(4):
        keys=[a for a in range(4) if a!=j]
        for a in keys[1:]:
            z=f(a,a,j);sparseadd(z,f(keys[0],keys[0],j),-1);gen.append(z)
    b=Basis()
    for z in gen:b.offer(z.copy())
    assert len(b.cols)==20
    H=chart()[0]
    for h in H[:8]:
        for j in range(4):
            z=exterior(vec(tuple(h)+(0,)*6),form(h,unit(5,j))[1][1])
            assert not b.remainder(dict(z))
    return gen

def bounded(A,B):
    mx=lambda M:int(abs(M.data).max()) if M.nnz else 0
    assert A.shape[1]*mx(A)*mx(B)<2**61
    C=A@B;C.eliminate_zeros();return C

def image(maps,V,outdim):
    B=Basis()
    for op in maps:
        B.from_mat(bounded(op,V))
    assert len(B.cols)<=outdim
    return B

def pauli(g):
    Fs=[pmat(f) for f in g]
    N=[rawN(unit(11,j)) for j in range(11)]
    B=Basis()
    for F in Fs:B.from_mat(F)
    output=[B.record()]
    for step in range(2,10):
        controls()
        A=image(N,B.mat(352),352)
        B=image(Fs,A.mat(352),352)
        output.append(dict(**B.record(),routed_mid_rank=len(A.cols)))
        if not B.cols:break
    return output

def cs_operator(f,j):
    y=exterior(f,{1<<j:1});z=np.zeros(2048,dtype=np.int64)
    for m,c in y.items():z[m]=c
    b,a,sign,idx=cs_templates()
    return (free()[0]@csr(b,a,sign*z[idx],(165,165))).tocsr()

HS=list(combinations(range(11),2))+[(i,i) for i in range(11)]
def bosonic(g,mode,return_ops=False):
    # The Einstein transition uses trace reversal in the de Donder numerator.
    # Common nonzero normalizations can be omitted on each species word.
    groups={}
    if mode in ('cs','all'):groups['CC']=[cs_operator(f,j) for f in g for j in range(11)]
    ds=[tuple(unit(11,j)) for j in range(11)]
    if mode in ('mixed','all'):
        cf=[];hf=[]
        for f in g:
            for j,p in enumerate(ds):
                a=[];b=[];v=[]
                for c,m in enumerate(M3):
                    if m&(1<<j):continue
                    src=stress(f,{m|(1<<j):weightsign(1<<j,m)})
                    tr=trh(src)
                    for x,(h,i) in enumerate(HS):
                        q=9*src.get((h,i),0)-int((h+5 if h<5 else h-5 if h<10 else h)==i)*tr
                        if q:a.append(x);b.append(c);v.append(q)
                hf.append(csr(a,b,v,(66,165)))
                a=[];b=[];v=[]
                for c,(h,i) in enumerate(HS):
                    H={(h,i):1,(i,h):1};z={};sparseadd(z,f,trh(H));sparseadd(z,hact(H,f),-2)
                    for m,q in divergence(p,z).items():a.append(IX3[m]);b.append(c);v.append(q)
                cf.append(csr(a,b,v,(165,66)))
        groups['HC']=hf;groups['CH']=cf
    sizes={'C':165,'H':66}
    for ops in groups.values():
        for A in ops:A.eliminate_zeros()
    if return_ops:return sizes,groups
    from scipy.sparse import eye
    basis={i:eye(k,format='csr',dtype=np.int64) for i,k in sizes.items()};result=[]
    for step in range(1,10):
        controls();next_={i:Basis() for i in sizes}
        for (out,inp),ops in groups.items():
            B=next_[out]
            for A in ops:
                if A.nnz:B.from_mat(bounded(A,basis[inp]))
        result.append({i:v.record() for i,v in next_.items()})
        basis={i:v.mat(sizes[i]) for i,v in next_.items()}
        if not any(v.shape[1] for v in basis.values()):break
    return result

if __name__=='__main__':
    controls();st=perf_counter();g=fluxes();mode=sys.argv[1]
    tower=pauli(g) if mode=='pauli' else bosonic(g,mode)
    print(json.dumps(dict(mode=mode,flux_dimension=len(g),image_tower=tower,seconds=perf_counter()-st,
        criterion='Independent arbitrary flux in the 20-dimensional kernel of contraction and arbitrary routing vectors at each insertion. A zero image proves every word of that run length is zero.'),indent=2))
