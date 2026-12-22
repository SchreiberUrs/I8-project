"""Pole-domain audit and rational lifts of archived good-reduction determining frames."""
from A0011_quintic_cut import T,W,J,Q,N,controls
from flint import nmod_mat
from pathlib import Path
from itertools import combinations
from hashlib import sha256
import five_final_frames as F
import numpy as np,json
arc=T.P.root
B=W.parents[1]/'two-loop-B/work'
def read(p):return json.loads(p.read_bytes())
p=1009
def mod(x):
    q=Q(x);return q.numerator*pow(q.denominator,-1,p)%p
def gram(U):
    b=[z@J@z.T for z in np.hsplit(U,6)]
    def pf(z):return z[0,1]*z[2,3]-z[0,2]*z[1,3]+z[0,3]*z[1,2]
    return {e:pf(sum((b[i] for i in e),0*b[0])) for n in (2,3) for e in combinations(range(6),n) if n==2 or e[0]==0}
def lift(seed):
    rng=np.random.default_rng(seed)
    A=rng.integers(-7,8,(2,6)).astype(object);T0=rng.integers(-7,8,(2,6)).astype(object)
    ia=N.inv(A[:,:2]);T0[:,:2]=(-ia@A[:,2:]@T0[:,2:].T).T
    ai,bi=A;ac,bc=T0;k=ai*ac;assert all(k)
    f=rng.integers(-5,6,6).astype(object);f[0]=-Q(k[1:]@f[1:])/k[0]
    c=np.zeros(6,dtype=object);c[:2]=ia@np.array([0,k@(f*f)],dtype=object)
    U=np.zeros((3,4,12),dtype=object)
    U[0,:2,::2]=A;U[0,2:,1::2]=T0;U[1,1,1::2]=ac*f;U[1,3,::2]=ai*f;U[2,3,1::2]=c
    P=np.zeros((6,2),dtype=object);P[4:]=np.eye(2,dtype=int);P[:2]=-ia@A[:,4:]
    V=0*P;V[4:]=np.eye(2,dtype=int);V[2:4]=-N.inv(T0[:,2:4])@T0[:,4:]
    D=np.zeros((12,4),dtype=object);D[::2,:2]=P;D[1::2,2:]=V
    K=np.eye(12,dtype=int)[:,[0,2,5,7]]
    u=(U,K,D);z=F.K.init(seed,p)
    assert all(np.array_equal(np.vectorize(mod,otypes=[np.int64])(a),b%p) for a,b in zip(u,z))
    for h in range(5):
        L=U[0]+h*U[1]+h*h*U[2]
        assert not np.any(L@F.K.Ji@L.T) and all(not z[:,0]@F.K.J4@z[:,1] for z in np.hsplit(L,6))
    return u
def main():
    controls();sysfile=B/'B6-six-tail-system.json';sys=read(sysfile)
    old=[]
    for r in sys['row_order']:
        u=F.frame(r['seed'])[0];data=[]
        for e,v in gram(u[0]).items():
            if v:continue
            assert len(e)==2
            samples=[gram(u[0]+h*u[1]+h*h*u[2])[e] for h in range(9)]
            data.append(dict(pair=e,identically_zero=not any(samples)))
        old.append(dict(seed=r['seed'],degree=r['degree'],singular=data))
    db=arc/'five-complete-jets-1009-3-210.json';matfile=arc/'five-complete-matrix-1009-3-210.npy'
    ops=arc/'five-angular-fibre-1009.npz';op=np.load(ops);sz=[op['D'+str(j)].shape[0] for j in range(4)]
    seeds=read(db)['seeds'];M=np.load(matfile).reshape(len(seeds),sum(sz),140)
    canonical=W.parents[2]/'work/two-loop/chi9-seven/SEXTIC-HOMOGENEOUS-KERNEL.json'
    K=np.array([[mod(c) for c in row] for row in read(canonical)['kernel']],dtype=np.int64).T
    db0=arc/'five-complete-jets-1009-0-210.json';mf0=arc/'five-complete-matrix-1009-0-210.npy'
    s0=read(db0)['seeds'];M0=np.load(mf0).reshape(len(s0),sz[0],140)
    blocks=[(s,1,M[i,:sum(sz[:2]),:139]) for i,s in enumerate(seeds)]
    blocks.extend((s,0,M0[i,:,:139]) for i,s in enumerate(s0) if s not in seeds)
    rows=[];tests=[];bad=[]
    for s,d,block in blocks:
        u=lift(s);gm=gram(u[0][0])
        if any(not mod(v) for v in gm.values()):bad.append(s);continue
        tests.append(dict(seed=s,degree=d,row_offset=len(rows),unit_masses_mod_p=[mod(v) for v in gm.values()]))
        rows.extend(block.tolist())
    A=np.array(rows,dtype=np.int64);assert not np.any(A@K%p)
    cols=sys['pivot_columns'];R=nmod_mat(A[:,cols].T.tolist(),p)
    red,r=R.rref();assert r==131
    ids=[next(j for j in range(red.ncols()) if red[i,j]) for i in range(r)]
    ds=int(nmod_mat(A[np.ix_(ids,cols)].tolist(),p).det());assert ds
    return dict(archived=old,original_singular_frame_blocks=sum(bool(r['singular']) for r in old),
                generic_tests=tests,rejected_seeds=bad,degree0_count=sz[0],degree1_count=sz[1],
                minor_rows=ids,minor_columns=cols,minor_mod_1009=ds,generic_rank_Q=131,
                source_hashes={q.name:sha256(q.read_bytes()).hexdigest() for q in [Path(__file__),sysfile,canonical,db,matfile,db0,mf0,ops,Path(F.__file__),Path(F.K.__file__)]})
if __name__=='__main__':print(json.dumps(main(),indent=1))
