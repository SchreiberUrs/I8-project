"""Cohomology map of the actual stabilizer Killing form to the trivial coefficient."""
from B5_soft_stabilizer_ce import *
def gr(t,m,g,w):
    uu,cc=ordw(t,m);return cc.get(w,[])
def ck(t,wt):
    wt=tuple(wt)
    mw,A=rep(2,1);nw,B=rep(0,0)
    _,D=diff(t,mw,A);_,E=diff(t-1,nw,B)
    src=gr(t,mw,A,wt);tar=gr(t,nw,B,wt);ix={v:j for j,v in enumerate(tar)}
    degree=len(mw);masks=list(combinations(range(6),t))
    ff=np.array([np.trace(K[i]@K[j]) for i,j in combinations_with_replacement(range(14),2)])
    F=np.zeros((len(tar),len(src)),np.int64)
    for j,v in enumerate(src):
        mask,lab=divmod(v,degree)
        if ff[lab]:F[ix[mask],j]=ff[lab]
    d=D[wt];z=fmpz_mat(d.tolist()) if len(d) else fmpz_mat(0,len(src))
    ker,nn=z.nullspace()
    prev=E.get(wt);old=fmpz_mat(prev.tolist()) if prev is not None and prev.size else fmpz_mat(len(tar),0)
    val=fmpz_mat(F.tolist())*ker;inc=fmpz_mat([list(a)+list(b) for a,b in zip(old.tolist(),val.tolist())]).rank()-old.rank()
    print('orbital degree',t,'weight',wt,'map rank to trivial cohomology',inc,flush=True)
    return inc
if __name__=='__main__':
    ck(4,(-1,-2,-3));ck(6,(-3,-3,-3))


