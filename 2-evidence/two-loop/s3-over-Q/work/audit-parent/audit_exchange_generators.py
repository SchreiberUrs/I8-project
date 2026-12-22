"""Supplementary packet and generator checks, independently of which canonical map tau uses."""
from audit_exchange_orbits import *
from audit_exchange_integrals import num
import numpy as np

def check():
    guard()
    prime=mod.P
    g=np.eye(5,dtype=np.int64)
    g[:,4]=mod.MOM[9]
    assert np.array_equal(g@g,np.eye(5,dtype=np.int64))
    swap=[*range(8),9,8]
    assert np.array_equal(mod.MOM@g.T,mod.MOM[swap])
    v1=mod.s3_pols(1).reshape(262,4,10,5)
    v2=mod.s3_pols(2).reshape(262,4,10,5)
    answer=v1@g.T
    answer[:,:,8]=v1[:,:,8]@g
    assert np.array_equal(answer%prime,v2[:,:,swap,:])
    plan=json.loads((work/'orbit-census.json').read_bytes())
    sums=Counter();counts=[]
    for spec in plan:
        shape=tuple(spec['shape']);group=actions(shape)
        _,item=next(enumerate(spec['sample']))
        p=tuple(tuple(x) for x in item['p']);rows=item['rows']
        record=[]
        for action in group[1:]:
            dest=images(p,swap_paths(shape))[group.index(action)]
            dsg=next(t['edge_sign'] for t in spec['signs'] if t['action']==action)
            currents(shape,p,action)
            assert (mod.jacobian(dest)-dsg*mod.jacobian(p))%prime==0
            n=0;nz=0
            for o,pol,label in [(1,v1,8),(2,v2,9)]:
                z=np.ascontiguousarray(pol[rows].reshape(-1,10,5))
                u=num(shape,p,label,z); v=num(shape,dest,label,z)
                for t,x in u.items():
                    tt=mapped_coloring(t,shape,action)
                    sig=wick(t)[0];sg2=wick(tt)[0]
                    for before,after in zip(x,v[tt],strict=True):
                        assert (sig*before-dsg*sg2*after)%prime==0
                        n+=1;nz+=bool(before)
            sums['coordinates']+=n;sums['nonzero']+=nz
            record.append(dict(action=action,comparisons=n,nonzero=nz))
        counts.append(dict(shape=shape,checks=record))
    out=dict(packet_row_axes=len(v1)*4,prime=prime,totals=dict(sums),shapes=counts)
    (work/'generator-checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(dict(sums))
if __name__=='__main__':check()
