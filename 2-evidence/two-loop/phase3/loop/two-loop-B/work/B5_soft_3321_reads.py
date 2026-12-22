"""Two explicit rational high-exchange-even tests in the singly shifted 3321 sector."""
from B5_soft_mixed_exact import *
from pathlib import Path
from math import gcd
from functools import reduce
import json
ks=('large','large','mid','small')
def make(dual,ops):
    m=Exact(ks,7,dual);n,X=m.start();Z={d:x.copy() for d,x in X.items()}
    for d,x in X.items():
        e=(d[1],d[0],d[2],d[3]);src,_=m.indices(d,(0,0,0));_,ix=m.indices(e,(0,0,0))
        Z[e][[ix[b,a,c,h] for a,b,c,h in src]]+=(-1)**(d[0]*d[1])*x
    a=(0,0,0);out=Z
    for o in ops:out=m.apply(a,out,o);a=add(a,W[o])
    G=fmpz_mat(n,n)
    for x in out.values():assert bounded(x)**2*len(x)<2**62;G+=fmpz_mat((x.T@x).tolist())
    N,num=G.nullspace();cols=[]
    for j in range(num):
        v=[int(N[i,j]) for i in range(n)];g=reduce(gcd,v)
        cols.append(np.array([u//g for u in v],np.int64))
    return m,Z,np.array(cols,np.int64).T
def build():
    m,H,X=make(False,[7]);t,J,Y=make(True,range(8))
    C=np.zeros((Y.shape[0],X.shape[0]),np.int64)
    for d,h in H.items():
        a,_=m.indices(d,(0,0,0));_,ix=t.indices(d,(0,0,0));C+=J[d][[ix[tuple(v)] for v in a]].T@h
    M=Y.T@C@X;_,cs,rs=rr(M%P,P);assert len(cs)==2
    co=M[np.ix_(rs,cs)];det=int(fmpz_mat(co.tolist()).det());assert det
    return dict(label=[3,3,2,1],basis='Exact.start at 1000003; symmetrize each indicated scalar column by 1+(01) including graded sign',
                joint_cycles=X[:,cs].T.tolist(),dual_top_annihilators=Y[:,rs].T.tolist(),pairing=co.tolist(),determinant=det)
if __name__=='__main__':
    out=build();p=Path(__file__).with_name('B5-soft-3321-reads.json')
    if p.exists():assert json.loads(p.read_bytes())==out
    else:p.write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)

