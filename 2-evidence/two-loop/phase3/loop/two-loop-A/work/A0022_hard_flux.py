"""All physical and FP Hessians with one hard external three-form; exact low-rank cuts and coherent KS controls."""
from functools import cache
from itertools import combinations
from time import perf_counter
from hashlib import sha256
import json
import numpy as np
import physical_gravitino_cut
from flint import fmpq_mat
from A0012_physical_kernels import free,pauli_templates,dC,exterior,vec,IX4,M4,C3,C4,M3,csr,cs_templates,weightsign
from A0021_fixture import mom,eta,dual,dot
from A0022_rank_three_waves import point
from A0013_angular_transfer import controls
ID=np.eye(11,dtype=np.int64);HIDX=list(combinations(range(11),2))+[(j,j) for j in range(11)]
def Q(x):return fmpq_mat(np.asarray(x).tolist())
def basis_form(s,axes):
    z={0:1}
    for v in [s,*[ID[j] for j in axes]]:z=exterior(z,vec(v))
    return z
def array(data):
    f=np.zeros(330,np.int64)
    for m,z in data.items():f[IX4[m]]=z
    return f
def metric4(x):
    y=np.empty_like(x)
    for j,I in enumerate(C4):
        d=[dual[i] for i in I];sg=(-1)**sum(u>v for k,v in enumerate(d) for u in d[:k])
        y[IX4[sum(1<<u for u in d)]]=sg*x[j]
    return y
def apply(X,f):
    out=np.zeros(330,np.int64)
    for j in np.flatnonzero(f):
        m=M4[j]
        for t,i in enumerate(C4[j]):
            other=m^(1<<i)
            for h in np.flatnonzero(X[:,i]):
                if other&(1<<int(h)):continue
                out[IX4[other|(1<<int(h))]]+=int(f[j])*int(X[h,i])*(-1)**t*weightsign(1<<int(h),other)
    return out
def maxwell(f,k):
    rows=[]
    for i,j in HIDX:
        H=np.zeros((11,11),np.int64);H[i,j]=H[j,i]=1;X=H@eta
        rows.append(metric4(np.trace(X)*f-2*apply(X,f)))
    return np.stack(rows)@dC(k).toarray()
def cs(F,k):
    table=np.zeros(2048,np.int64)
    for m,v in exterior(F,vec(k)).items():table[m]=v
    a,b,sg,where=cs_templates();A=csr(a,b,sg*table[where],(165,165));A.eliminate_zeros();return A.toarray()
def spin(f):
    return np.asarray(pauli_templates()[0].T@f).reshape(352,352)
def dirac(v,g):return sum((int(t)*b.toarray() for t,b in zip(v,g) if t),np.zeros((32,32),np.int64))
def independent_rows(A):
    rr,r=A.transpose().rref()
    return [next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]
def cut(raw):
    A=Q(raw);rows=independent_rows(A);cols=independent_rows(A.transpose());assert len(rows)==len(cols)
    M=fmpq_mat([[A[i,j] for j in cols] for i in rows]);U=fmpq_mat([[A[i,j] for j in cols] for i in range(A.nrows())])
    V=M.solve(fmpq_mat([[A[i,j] for j in range(A.ncols())] for i in rows]))
    assert U*V==A
    return A,U,V
def assemble(p,axes,k):
    F=basis_form(p,axes);f=array(F);cs0=cs(F,k);M=maxwell(f,k);Pa=spin(f)
    Z=np.zeros((66,66),np.int64);BC=np.block([[Z,M],[M.T,cs0]])
    g=free()[1];ff=dirac(p,g)
    for i in axes:ff=ff@g[i].toarray()
    assert not np.any(ff@ff)
    # Along H=a^2 with a inside the isotropic hard blade, frame variations on both open
    # gravitini vanish. Each independent vector-spinor component is tested.
    a=ID[axes[-1]];A=np.kron(np.outer(a,a)@eta,np.eye(32,dtype=np.int64))
    assert not np.any(A.T@Pa) and not np.any(Pa@A)
    assert not np.any(apply(np.outer(a,a)@eta,f))
    return [BC,Pa,-ff],dict(CS_matrix=int(Q(cs0).rank()),HC_mixing=int(Q(M).rank()),
        fixed_F_metric_source_rank=int(Q(np.stack([apply(np.outer(ID[i],ID[j])@eta+np.outer(ID[j],ID[i])@eta,f) for i,j in HIDX])).rank()))
def trace(A):return sum(A[i,i] for i in range(A.nrows()))
def test(rank):
    ps=mom()[1] if rank==4 else point(9,128)[0];k=np.array([2,-1,3,1,2,0,1,-2,1,3,1],np.int64)
    axes=((2,3,4),(7,8,9));banks=[];docs=[]
    for p,inds in zip(ps[:2],axes):
        assert all(not dot(p,ID[j]) for j in inds)
        mats,aux=assemble(p,inds,k);systems=[cut(a) for a in mats]
        docs.append(dict(momentum=p.tolist(),hard_axes=inds,block_dimensions=[a.shape[0] for a in mats],
            exact_block_ranks=[u.ncols() for a,u,v in systems],integer_nonzeros=[int(np.count_nonzero(a)) for a in mats],**aux));banks.append(systems)
    rng=np.random.default_rng(2202)
    sewing=[]
    for (A,U,V),(D,W,Z) in zip(*banks):
        sz=A.nrows();N=Q(rng.integers(-2,3,(sz,sz),dtype=np.int64));M=Q(rng.integers(-2,3,(sz,sz),dtype=np.int64))
        ts=perf_counter();value=trace(A*N*D*M);elapsed=perf_counter()-ts
        ts=perf_counter();cutvalue=trace((V*N*W)*(Z*M*U));ct=perf_counter()-ts
        assert value==cutvalue and value
        sewing.append(dict(full_open_dimensions=sz,cut_dimensions=[U.ncols(),W.ncols()],rational=str(value),
            direct_seconds=elapsed,cut_seconds=ct))
    return dict(rank=rank,vertices=docs,complete_block_sews=sewing)
def main():
    st=perf_counter();controls();result=[test(r) for r in (3,4)]
    print(json.dumps(dict(rows=result,seconds=perf_counter()-st,conventions='Contravariant three-forms in the eleven-dimensional Witt frame, symmetric de Donder metric slots, world vector-spinor, flat gamma-trace ghost. The four nonzero singleton blocks are Maxwell HC, CS CC, Pauli SS and commuting FP ww. Fixed nonzero CJS blockwise action factors suppressed; all ranks and aligned zeros persist.'),indent=2))
if __name__=='__main__':main()



