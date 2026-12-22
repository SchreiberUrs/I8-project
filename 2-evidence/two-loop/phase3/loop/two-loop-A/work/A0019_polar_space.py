"""All polarization packets at the released center, accounting for identical momenta.

The eight independent linear potential slots have dimensions 3. The two
pairs of identical momenta give two symmetric squares. Evaluate on all
6x6x3x3x3x3 basis packets. Public fixtures are independent checks.
"""
from functools import reduce
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from time import perf_counter
import hashlib
import json
import sys
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat
from A0019_curvature_span import ROOT,packet,evaluate
from A0019_nine_forms import pack_values,chart,vp
from A0019_forms_span import span as base_forms
from A0019_forms_extend import extra,span as more_forms
from A0013_angular_transfer import controls

SHAPE=(6,6,3,3,3,3)
PAIRS=list(combinations_with_replacement(range(3),2))
def design(p):
    h=np.array(chart()[0][:8],dtype=np.int64)[:,:4]
    assert np.array_equal(h[0],h[1]) and np.array_equal(h[2],h[3])
    where=[int(np.flatnonzero(k)[0]) for k in h]
    assert all(z[i]==1 for z,i in zip(h,where))
    ids=[[a for a in range(4) if a!=i] for i in where]
    basis=[]
    for x,y,i,j,k,l in product(*(range(d) for d in SHAPE)):
        z=PAIRS[x]+PAIRS[y]+(i,j,k,l)
        ps=[[int(t==ids[a][q]) for t in range(4)] for a,q in enumerate(z)]
        basis.append((None,None,ps))
    f,w=vp.load_public()
    vectors=[]
    for item in f:
        a=np.array(item[2],dtype=np.int64)
        A=[(v-v[piv]*k)[keep] for v,piv,k,keep in zip(a,where,h,ids)]
        def sym(z,y):return np.array([z[i]*y[j]+(i!=j)*z[j]*y[i] for i,j in PAIRS])
        mats=[sym(A[0],A[1]),sym(A[2],A[3])]+A[4:]
        vectors.append(reduce(np.kron,mats)%p)
    return basis,np.array(vectors,dtype=np.int64),[int(v)%p for v in w]

def save_basis(A,name,p):
    # A column rank proof with at most 700 new columns in memory at a time.
    # Work with the restriction to previously independent rows for the first
    # elimination. New directions are the columns of the residual on the other rows.
    n,k=A.shape
    b=np.empty((n,0),dtype=np.int64)
    piv=[];rows=[];steps=[]
    for start in range(0,k,600):
        controls()
        block=A[:,start:start+600].astype(np.int64)
        if piv:
            old=nmod_mat(b[rows].tolist(),p)
            co=old.solve(nmod_mat(block[rows].tolist(),p))
            coeff=np.array(co.tolist(),dtype=np.int64)
            assert b.shape[1]*(p-1)**2<2**53
            residual=(block-(b.astype(np.float64)@coeff.astype(np.float64)).astype(np.int64))%p
            assert not np.any(residual[rows])
        else:residual=block
        active=np.flatnonzero(np.any(residual,axis=1))
        if not len(active):continue
        S,r=nmod_mat(residual[active].tolist(),p).rref()
        cs=[next(j for j in range(S.ncols()) if S[i,j]) for i in range(r)]
        T,rt=nmod_mat(residual[active][:,cs].T.tolist(),p).rref();assert r==rt
        rs=[int(active[next(j for j in range(T.ncols()) if T[i,j])]) for i in range(r)]
        b=np.column_stack((b,block[:,cs]));piv.extend(start+j for j in cs);rows+=rs
        steps.append([start,r,len(piv)])
        if len(piv)==n:break
    det=int(nmod_mat(b[rows].tolist(),p).det());assert det
    path=ROOT/f'A0019-basis-{name}-{p}.npz'
    np.savez_compressed(path,matrix=b.astype(np.uint32),pivot_rows=rows,pivot_columns=piv)
    return dict(rank=len(piv),pivot_minor=det,steps=steps,sha256=hashlib.sha256(path.read_bytes()).hexdigest())

def main():
    p=int(sys.argv[1]);kind=sys.argv[2];st=perf_counter();basis,P,w=design(p)
    allparts=[];elapsed=[]
    if kind=='curvature':
        public=np.load(ROOT/f'A0019-curvature-span-{p}.npz')['matrix']
    elif kind=='forms':
        public=np.load(ROOT/f'A0019-forms-span-{p}.npz')['matrix']
    for start in range(0,len(basis),420):
        controls();u=perf_counter();batch=basis[start:start+420];ext=batch,[0]*len(batch)
        if kind=='curvature':
            z=packet(p,ext);a=evaluate(z,p)[0]*192%p
        else:
            z=pack_values(p,ext)
            if kind=='forms':a=base_forms(z,p)[0]
            else:a=more_forms(z,extra(p,ext),p,int(kind.removeprefix('forms_')))[0]
        allparts.append(a.astype(np.uint16 if p<65536 else np.uint32));elapsed.append(perf_counter()-u)
    A=np.vstack(allparts);del allparts
    sample=list(range(0,A.shape[1],49))
    if kind in ('curvature','forms'):
        assert np.array_equal(P@A[:,sample].astype(np.int64)%p,public[:,sample].astype(np.int64))
    raw=ROOT/f'A0019-polar-{kind}-{p}.npz'
    np.savez_compressed(raw,matrix=A)
    u=perf_counter();info=save_basis(A,kind,p)
    T=(np.array(w,dtype=np.int64)@P%p).reshape(SHAPE);flat={}
    for k in range(1,4):
        for left in combinations(range(6),k):
            right=tuple(i for i in range(6) if i not in left);m=int(np.prod([SHAPE[j] for j in left]))
            z=T.transpose(left+right).reshape(m,-1)
            if min(z.shape)<30:continue
            flat[','.join(map(str,left))]=int(nmod_mat(z.tolist(),p).rank())
    print(json.dumps(dict(prime=p,kind=kind,shape=list(A.shape),nonzero_packet_rows=int(np.count_nonzero(np.any(A,axis=1))),
       public_full_column_rechecks=len(sample) if kind in ('curvature','forms') else 0,
       raw_matrix_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),basis=info,
       target_flattenings=flat,blocks_seconds=elapsed,rank_seconds=perf_counter()-u,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
