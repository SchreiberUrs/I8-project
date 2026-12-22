"""Singly shift the last k1 on the K=6 row and choose two sparse exact cohomology tests."""
from B5_soft_mixed_exact import *
from pathlib import Path
from math import gcd
from functools import reduce
import json
Wdir=Path(__file__).parent
ks=('large','small','small','small')
def basis(dual,ops):
    m=Exact(ks,7,dual);m.degree=m.top-16
    check_legs(m);n,X=m.start();a=(0,0,0);out=X
    print('start',dual,n,sum(len(x) for x in X.values()),flush=True)
    for o in ops:out=m.apply(a,out,o);a=add(a,W[o])
    G=fmpz_mat(n,n)
    for x in out.values():
        if bounded(x)**2*len(x)<2**62:G+=fmpz_mat((x.T@x).tolist())
        else:
            z=fmpz_mat(x.tolist());G+=z.transpose()*z
    ker,num=G.nullspace();cols=[]
    for i in range(num):
        v=[int(ker[j,i]) for j in range(n)];d=reduce(gcd,v);cols.append([q//d for q in v])
    print('kernel',dual,num,flush=True)
    return m,X,np.array(cols,np.int64).T
def run():
    m,X,V=basis(False,[7]);t,Y,U=basis(True,range(8));n=len(V)
    C=np.zeros((n,n),np.int64)
    for d,x in X.items():
        A,_=m.indices(d,(0,0,0));_,idx=t.indices(d,(0,0,0))
        C+=Y[d][[idx[tuple(u)] for u in A]].T@x
    A=U.T@C@V;assert fmpz_mat(A.tolist()).rank()==2
    weights=[]
    for j,v in enumerate(U.T):
        count=sum(np.count_nonzero(x@v) for x in Y.values())
        weights.append((count,int(np.max(np.abs(v))),j))
    chosen=[];rows=[]
    for _,__,j in sorted(weights):
        if fmpz_mat(rows+[A[j].tolist()]).rank()>len(rows):chosen.append(j);rows.append(A[j].tolist())
        if len(rows)==2:break
    v=U[:,chosen];data=[]
    for d,y in Y.items():
        vals=y@v;ids,_=t.indices(d,(0,0,0))
        for coord,ab in zip(ids,vals):
            if np.any(ab):data.append([d,coord.tolist(),ab.tolist()])
    obj=dict(grading=['large','small','small','small'],cycles=V.shape[1],dual_kernel=U.shape[1],scalar_dimension=n,chosen=chosen,terms=data)
    (Wdir/'B6-3111-split.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print(n,U.shape,V.shape,chosen,len(data),flush=True)
if __name__=='__main__':run()

