"""Rank of genuinely ambient R^2 F^7 boundaries on the 262 screened uppers.

The 3,375 covariant contractions vary the six extra neutral derivative
labels on F4,F5,F6. All F/R symbols are retained. Compute the complete
three-index coefficient tensor by matrix multiplication with a proved
exact-double intermediate bound before reduction to the indicated prime.
"""
from itertools import combinations,permutations
from pathlib import Path
from time import perf_counter
from fractions import Fraction as Q
import ast
import gzip
import json
import sys
import hashlib
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat
from A0012_onepoint_upper import chart,vp
from A0012_top_waves import form
from A0019_metric_parent import EPS,SIGN,PERMS,residue
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
PAIR=[list(combinations([j for j in range(7) if j!=k],2)) for k in (4,5,6)]


def packet(p,external=None):
    h0,sh,allp=chart()
    h=np.array(h0,dtype=np.int64)
    pts=h[:8,:4]
    fixtures,weights=vp.load_public() if external is None else external
    n=len(fixtures)
    pol=np.array([z[2] for z in fixtures],dtype=np.int64)
    F=np.zeros((n,8,4,4),dtype=np.int64)
    for a,b,c,d in EPS:
        F[:,:,c,d]+=SIGN[a,b,c,d]*pts[None,:,a]*pol[:,:,b]
    cov=np.einsum('fiab,jb->fija',F,pts)%p
    e=np.einsum('fiab,ja,kb->fijk',F,pts,pts)%p
    w=np.zeros((n,8,8),dtype=np.int64)
    for a,b,c,d in EPS:w+=SIGN[a,b,c,d]*F[:,:,a,b,None]*F[:,None,:,c,d]
    w%=p
    det=np.zeros((8,8,8,8),dtype=np.int64)
    for a,b,c,d in EPS:det+=SIGN[a,b,c,d]*np.einsum('i,j,k,l->ijkl',pts[:,a],pts[:,b],pts[:,c],pts[:,d])
    A=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    marks=np.zeros((n,8,8,4,4),dtype=np.int64)
    arrays={}
    for o in (0,1):
        b=8+o;s=9-o
        for ax in range(4):
            state=A[4*o+ax]
            amp=residue(state['trace_over_lift_volume'],p)
            ds=np.zeros(5,dtype=np.int64)
            for pair,val in state['physical']['H']:
                u,v=ast.literal_eval(pair)
                assert 5<=u<10 and v==10
                ds[u-5]=residue(val,p)
            dx=pts@ds[:4]%p
            pot={int(i):Q(v) for i,v in state['charged_C'] if int(i)<32}
            flux={}
            for i,x in enumerate(h[b]):
                for blade,y in pot.items():
                    if blade>>i&1:continue
                    mask=blade|(1<<i);sgn=(-1)**((blade&((1<<i)-1)).bit_count())
                    flux[mask]=flux.get(mask,0)+int(x)*y*sgn
            stress=np.zeros((n,8,4,4),dtype=np.int64)
            for m in range(8):
                q=np.zeros((n,4),dtype=np.int64)
                for u in range(4):
                    for l,j in combinations(range(4),2):
                        mm=(1<<l)|(1<<j)|16
                        if mm>>u&1:continue
                        v=residue(flux.get(mm|(1<<u),0),p)
                        sgn=(-1)**((mm&((1<<u)-1)).bit_count())
                        q[:,u]+=v*sgn*F[:,m,l,j]
                sq=2*sum(Q(allp[b][i+5])*int(pts[m,i]) for i in range(4))
                coeff=residue(-1/sq,p)
                stress[:,m]=(np.einsum('a,fb->fab',pts[m],q)+np.einsum('fa,b->fab',q,pts[m]))*coeff%p
            arrays[o,ax]=stress
            marks=(marks+stress[:,:,None]*dx[None,None,:,None,None]*(amp*int(h[s,4])**7%p))%p
    archived=0;horizontal=0;missing=0
    if external is None:
        with gzip.open(ROOT/'A0012-upper-payload-231.jsonl.gz','rt') as stream:
            for line in stream:
                j,o,ax,_,bos,_=json.loads(line)
                actual=np.zeros((8,4,4),dtype=np.int64)
                for mask,(tag,scale,wave) in bos:
                    if tag!='H' or mask.bit_count()!=1:continue
                    factor=residue(scale,p)
                    for index,val in wave:
                        u,v=divmod(index,11)
                        if u>=5 or v>=5:continue
                        assert u<4 and v<4
                        horizontal+=1
                        actual[mask.bit_length()-1,u,v]=actual[mask.bit_length()-1,v,u]=factor*val%p
                assert np.array_equal(actual,arrays[o,ax][j])
                archived+=1
        assert archived==1848 and horizontal==34846
    return dict(w=w,e=e,cov=cov,marks=marks,det=det,weights=[int(v) for v in weights],archived=archived)


def evaluate(z,p):
    n=len(z['weights'])
    out=np.zeros((n,15,15,15),dtype=np.int64)
    dmax=0;nnz=0
    for m in range(8):
        controls()
        I=np.array([j for j in range(8) if j!=m])[PERMS].T
        det=z['det'][I[0],I[1],I[2],I[3]]
        use=np.flatnonzero(det)
        J=I[:,use];det=det[use]
        dmax=max(dmax,len(use))
        assert len(use)*(p-1)**2 < 2**53
        assert 16*(p-1)**3 < 2**63
        pair=[[(J[u],J[v]) for u,v in pp] for pp in PAIR]
        for f in range(n):
            a=z['cov'][f,J[2],J[5]];b=z['cov'][f,J[3],J[6]]
            g=np.einsum('ra,rab,rb->r',a,z['marks'][f,m,J[4]],b,optimize=False)%p
            g=g*z['w'][f,J[0],J[1]]%p*det%p
            live=np.flatnonzero(g)
            nnz+=len(live)
            if not len(live):continue
            x,y,v=[np.array([z['e'][f,J[k],i,j][live] for i,j in frames],dtype=np.int64).T
                   for k,frames in zip((4,5,6),pair)]
            left=(g[live,None]*x%p).T.astype(np.float64)
            right=(y[:,:,None]*v[:,None,:]%p).reshape(len(live),225).astype(np.float64)
            out[f]+=(left@right).astype(np.int64).reshape(15,15,15)%p
    return out.reshape(n,-1)%p,dmax,nnz


def main():
    st=perf_counter();p=int(sys.argv[1]) if len(sys.argv)>1 else 1009
    controls()
    z=packet(p)
    ready=perf_counter()
    A,limit,live=evaluate(z,p)
    A=A*(12*16)%p
    T=perf_counter()
    dim=nmod_mat(A.tolist(),p)
    S,rank=dim.rref()
    pivots=[next(j for j in range(S.ncols()) if S[i,j]) for i in range(rank)]
    rect=A[:,pivots]
    R,rt=nmod_mat(rect.T.tolist(),p).rref()
    rp=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(rt)]
    assert rt==rank
    minor=int(nmod_mat(A[np.ix_(rp,pivots)].tolist(),p).det()) if rank else 1
    assert minor
    target=z['weights']
    # Third pair is reversed in the original ordered action.
    exact_col=np.ravel_multi_index((PAIR[0].index((3,6)),PAIR[1].index((0,2)),PAIR[2].index((3,4))),(15,15,15))
    actual=-sum((v%p)*int(x) for v,x in zip(target,A[:,exact_col]))%p
    if p==1009:assert actual==40
    if p==65537:assert actual==53896
    payload=ROOT/f'A0019-curvature-span-{p}.npz'
    np.savez_compressed(payload,matrix=A.astype(np.uint32),pivot_rows=rp,pivot_columns=pivots)
    print(json.dumps(dict(prime=p,shape=list(A.shape),rank_lower_bound=rank,minor=minor,pivot_rows=rp,pivot_columns=pivots,
       source_row_on_named_column=actual,direct_stress_rechecks=z['archived'],max_dot_terms=limit,
       active_geometry_products=live,sha256=hashlib.sha256(payload.read_bytes()).hexdigest(),
       field_strength_multiplier=12,curvature_multiplier=16,prepare_seconds=ready-st,
       evaluate_seconds=T-ready,rref_seconds=perf_counter()-T,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
