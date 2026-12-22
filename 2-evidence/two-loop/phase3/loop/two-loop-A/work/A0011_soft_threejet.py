"""Test the universal five-branch soft cubic jet identities directly on two polarized pencils."""
from A0011_middle_crt import p8,bound,controls,det4,prod,fq,ED,Q,W,digest,O
from A0011_soft_pencil import line
from A0011_quintic_covariant import five,N,S
from flint import fmpq_mat
from itertools import combinations
from pathlib import Path
import numpy as np,json
def run(seed):
    P,X,Y,ds=p8(seed);s=P[:,0];hard=P[:,2:];D=np.column_stack((s,X[:,1],Y[:,1]))
    ix=next(k for k in combinations(range(4),3) if N.det(D[list(k)]));I=N.inv(D[list(ix)])
    dirs=[];out=[]
    ch=[[(r[0][1]*w[0]-w[0][1]*r[0])[2:]] for r,w in zip(ds[::2],ds[1::2])]
    child=five(hard,ch)
    for j,B in enumerate(np.hsplit(hard,5),1):
        a,b=B.T;v=b*(s@O@a)-a*(s@O@b);alpha,x,y=I@v[list(ix)];assert np.array_equal(D@[alpha,x,y],v)
        dirs.append((x,y));l=line(P,X*x+Y*y);rr=[line(r,u*x+v*y) for r,u,v in ds]
        m={e:det4(l[:,[2*e[0],2*e[0]+1,2*e[1],2*e[1]+1]]) for e in ED}
        d=prod(v for e,v in m.items() if e[0]);k=prod(v[1] for e,v in m.items() if e[0]==0 and e[1]!=j)
        G,_=bound(l,rr,(0,j));c2=[g[2]/d[0] for g in G];c3=[(g[3]-b*d[1])/d[0] for g,b in zip(G,c2)]
        assert all(not g[0] and not g[1] for g in G) and all(not g for g in (m[0,j],))
        assert [Q(str(v/k)) for v in c2]==[-z for z in child],(seed,j,c2,k,child)
        out.append((list(map(str,dirs[-1])),[str(a/k) for a in c3]))
    assert not any(map(sum,zip(*dirs)))
    assert all(not sum(Q(c[k]) for v,c in out) for k in (0,1))
    A=fmpq_mat([[fq(x**(3-k)*y**k) for k in range(4)] for x,y in dirs])
    assert A.rank()==4
    return dict(seed=seed,common_leading_minus_five_wave=list(map(str,[-z for z in child])),directions_and_normalized_subleading=out,
       dimension_counts=[n+1 for n in range(4)],subleading_sum=['0','0'])
if __name__=='__main__':
    controls();print(json.dumps(dict(checks=[run(k) for k in (132,137)],
       inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011_middle_crt.py',W/'A0011_quintic_covariant.py',W/'A0011-middle-crt.json')}),indent=1))
