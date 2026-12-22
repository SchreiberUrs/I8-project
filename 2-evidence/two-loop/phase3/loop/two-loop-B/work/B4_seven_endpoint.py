"""Seven-field rank-two terminal differential by the Fischer adjoint norm."""
from pathlib import Path
from math import prod
from fractions import Fraction
import json,sys
from B4_seven_label_bound import invariant
from B4_six_spherical import ROOT
def cas(n,nu):
    return sum(v*(v+n+1-2*(i+1)) for i,v in enumerate(nu))
def dim(nu):
    v=tuple(nu)+(0,)*(4-len(nu))
    return prod(v[i]-v[j]+j-i for i in range(4) for j in range(i+1,4))//12
def main(rebuild=False):
    sys.path.insert(0,str(ROOT))
    import seven_endpoint_hooks as hook
    rows=json.loads((ROOT/'seven-endpoint-hooks.json').read_bytes());res=[]
    for rec in rows:
        k=rec['k'];r=k+2;p=2*k+1;n=4
        csum=3*r*(r+n-3)+(6-2*r)*p
        if rebuild:
            incoming=hook.multiplicities(k,p-1,(r+1,r,r-1))
            terminal=hook.multiplicities(k,p,(r,r,r))
            assert terminal=={tuple(z['nu']):z['target'] for z in rec['rows']}
            assert all(incoming.get(tuple(z['nu']),0)==z['source'] for z in rec['rows'])
        surv=[];total=0;rank=0
        for row in rec['rows']:
            nu=tuple(row['nu']);target=row['target'];aa=3*p+Fraction(cas(n,nu)-csum,2)
            assert aa>=0
            total+=dim(nu)*target
            if aa==0:
                surv.append((nu,target,dim(nu)*target))
            else:
                assert row['source']>=target
                rank+=dim(nu)*target
        assert total==rank+sum(x[2] for x in surv)
        res.append(dict(k=k,target=total,rank=rank,surviving=surv))
    assert [z['target']-z['rank'] for z in res]==[6,0,0,0,0,0]
    assert invariant((8,8,1,1))[0]==41
    return res
if __name__=='__main__':
    for r in main('--full' in sys.argv):print(r)
