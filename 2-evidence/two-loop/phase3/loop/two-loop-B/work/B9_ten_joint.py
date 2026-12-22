"""Incrementally restrict the complete global raw polynomial space to intrinsic and physical tests."""
from B9_ten_tests import *
from B9_flint_rank import C,u,ptr,idx,lib,native_mat
lib.nmod_mat_mul.argtypes=[ptr,ptr,ptr];lib.nmod_mat_mul.restype=None
def getrow(M,i,n):
    return np.ctypeslib.as_array(lib.nmod_mat_entry_ptr(M,i,0),shape=(n,))
def multiply(A,B):
    r,k=A.shape;l,s=B.shape;assert k==l
    if not r or not s:return np.zeros((r,s),dtype=np.uint16)
    with native_mat(A) as ma,native_mat(B) as mb:
        mc=(u*32)();lib.nmod_mat_init(mc,r,s,P)
        try:
            lib.nmod_mat_mul(mc,ma,mb);out=np.zeros((r,s),np.uint16)
            for i in range(r):out[i]=getrow(mc,i,s)
        finally:lib.nmod_mat_clear(mc)
    return out
def kernel(A):
    w=A.shape[1];t=monotonic()
    if A.shape[0]==0:return np.eye(w,dtype=np.uint16),0
    with native_mat(A) as M:
        rank=int(lib.nmod_mat_rref(M));pc=[]
        for i in range(rank):pc.append(int(np.flatnonzero(getrow(M,i,w))[0]))
        free=sorted(set(range(w))-set(pc));B=np.zeros((w,len(free)),dtype=np.uint16)
        for j,i in enumerate(free):B[i,j]=1
        for i,p in enumerate(pc):B[p]=(P-getrow(M,i,w)[free])%P
        return B,rank
def join(specs):
    base=json.loads((W/'B9-ten-complete-basis.json').read_bytes());n=base['r']
    blocks=[]
    for seed,lab in specs:
        p=W/f'B9-ten-tests-{seed}-{lab}.npz';z=np.load(p);A=z['tests'];assert A.shape[0]==n;ends=list(map(int,z['ends']));blocks.append((seed,lab,p,A,ends))
    K=None;log=[];t=monotonic();tag='-'.join(f'{s}L{l}' for s,l in specs)
    for stage,role in enumerate(['hard','shear','cubic','physical']):
        for seed,lab,path,A,ends in blocks:
            if K is not None and K.shape[1]==0:break
            b=(0 if stage==0 else ends[stage-1]);e=ends[stage]
            if b==e:continue
            obs=np.ascontiguousarray(A[:,b:e].T)
            red=obs if K is None else multiply(obs,K)
            ker,rank=kernel(red);K=ker if K is None else multiply(K,ker)
            log.append([role,seed,lab,rank,K.shape[1]])
            print(log[-1],'elapsed',round(monotonic()-t,1),flush=True)
        if stage in (2,3):np.save(W/(f'B9-ten-kernel-{tag}-{stage}.npy'),K)
    path=W/(f'B9-ten-joint-{tag}.json');path.write_text(json.dumps(dict(ambient=n,log=log,observations={z.name:sha256(z.read_bytes()).hexdigest() for _,_,z,_,_ in blocks},
        basis_hash=sha256((W/'B9-ten-complete-basis.json').read_bytes()).hexdigest(),kernel_dim=K.shape[1],inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),W/'B9_ten_tests.py',W/'B9SparseEval.cs',W/'B9_flint_rank.py')}),separators=(',',':'))+'\n')
    print(path.name,sha256(path.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':join([tuple(map(int,x.split(','))) for x in sys.argv[1:]])

