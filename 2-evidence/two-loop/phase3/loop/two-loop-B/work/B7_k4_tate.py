"""Four-times-shifted K=6 Ward cohomology for the new k=4 slice."""
import os,sys
from functools import cache
from types import SimpleNamespace
os.environ.setdefault('I8_TATE_PRIME','1000003')
os.environ['I8_TATE_LEGS']={'4200':'four,mid,zero,zero','4110':'four,small,small,zero'}[sys.argv[1]]
import B7_k4_module as M
import B5_soft_tate_weights as T
from B5_soft_tate_rational import configs,output,multiplicity,weightlist
import numpy as np
from flint import fmpz_mat
def arr(A):return np.array(A.tolist(),np.int64)
@cache
def factor(d):
    C=M.basis(d);A,D,wt=M.raw(d);n=len(wt)
    cols=[];left=[];weights=[]
    for w in sorted(set(map(tuple,wt))):
        rs=np.flatnonzero(np.all(wt==w,axis=1));js=np.flatnonzero(np.any(C[rs],axis=0))
        if not len(js):continue
        X=fmpz_mat(C[np.ix_(rs,js)].tolist());E,U=X.hnf(transform=True);r=len(js)
        assert E.rank()==r and all(not E[i,j] for i in range(r,E.nrows()) for j in range(r))
        V=arr(U.inv());U=arr(U); assert np.array_equal(U@V,np.eye(len(U),dtype=np.int64)), (d,w,U@V)
        H=np.zeros((n,r),np.int64);L=np.zeros((r,n),np.int64)
        H[rs]=V[:,:r];L[:,rs]=U[:r];cols.append(H);left.append(L);weights.extend([w]*r)
    H=np.column_stack(cols);L=np.vstack(left);assert np.array_equal(H@L@C,C),(d,np.max(np.abs(H)),np.max(np.abs(L)),np.max(np.abs(H@L@C-C)))
    assert np.array_equal(L@H,np.eye(H.shape[1],dtype=np.int64))
    X=np.array([L@f@H for f in A]);assert all(np.array_equal(H@g,f@H) for g,f in zip(X,A))
    return SimpleNamespace(C=H,left=L,A=X%M.P,weights=np.array(weights),rawD=D)
@cache
def d4(d):
    x=factor(d);y=factor(d+1);maps=[y.left@f@x.C for f in x.rawD]
    assert all(np.array_equal(y.C@g,f@x.C) for g,f in zip(maps,x.rawD))
    return np.array(maps)%M.P
T.mod=lambda k,d:factor(d) if k=='four' else M.mod(k,d)
T.diff=lambda k,d:d4(d) if k=='four' else M.diff(k,d)
def run():
    dims=[sum(multiplicity(t,a) for t in configs(i) for a in weightlist[i]) for i in (1,2,3)]
    print('case',sys.argv[1],'dimensions',dims,flush=True)
    ranks=[]
    for i in (1,2):
        g=output(i);ranks.append(g.rank());print('out',i,g.nrows(),ranks[-1],flush=True)
    H=dims[1]-sum(ranks);assert H>=0
    p=M.R/f'B7-k4-{sys.argv[1]}.json'
    p.write_text(M.json.dumps(dict(k=sys.argv[1],dims=dims,ranks=ranks,H1=H,
        inputs={f.name:M.sha256(f.read_bytes()).hexdigest() for f in map(lambda s:M.R/s,('B7_k4_module.py','B7_k4_tate.py','B5_soft_tate_weights.py','B5_soft_tate_rational.py'))}),indent=2)+'\n')
    print('H1',H,M.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()


