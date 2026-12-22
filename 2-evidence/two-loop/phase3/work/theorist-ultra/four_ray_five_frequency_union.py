"""A strict normalized rule on the union of the four-ray and five-frequency strata."""
from four_rays import np,hc,jets,proper,system,flint_types,pivots
from hashlib import sha256
from time import monotonic
from collections import Counter
import json,sys
def run(save):
    st=monotonic();blocks=[];names=('32111','22211','four-ray')
    for name in names[:2]:
        z=np.load(hc.HERE/('five-ordinary-'+name+'.npz'));blocks.append(np.column_stack((z['binary'],z['source80'])).astype(object))
    blocks.append(np.vstack([proper(jets(12,i,0),0) for i in range(0,240,12)]).astype(object))
    tag=[(name,i) for name,v in zip(names,blocks) for i in range(len(v))];a=np.vstack(blocks);T=system(a[:,:-1],a[:,-1]);M=np.asarray(T%1009,np.int64);c=pivots(M,1009)[0];assert 375 in c
    n=len(a);priority=np.r_[np.arange(n,len(T)),np.arange(n)];rows=priority[pivots(M[priority][:,c].T,1009)[0]].tolist();Z,R=flint_types()
    v=R(Z(T[rows][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon')
    num,de=v.numer_denom();w=[int(num[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(x*T[r,j] for r,x in zip(rows,w))==80*de*int(j==375) for j in range(376))
    z=dict(support=[tag[r] for r,x in zip(rows,w) if r<n and x],numerators=[str(x) for r,x in zip(rows,w) if r<n and x],auxiliary_rows=[r-n for r,x in zip(rows,w) if r>=n and x],auxiliary_numerators=[str(x) for r,x in zip(rows,w) if r>=n and x],denominator=str(de),four_ray_batch='twelve per batch, first indices 0,12,...,228',pins={p.name:h for p,h in hc.PINS.items()})
    if save:(hc.HERE/'four-ray-five-frequency-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('normalized mixed strata',dict(Counter(k for k,i in z['support'])),'denominator digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

