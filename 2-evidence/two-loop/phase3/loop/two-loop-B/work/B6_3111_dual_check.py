"""Verify the two saved 3111 duals directly on the ordinary Spin(7) and eight-charge maps."""
from B5_soft_mixed_exact import Exact,add,roots,W as weight,centered,bounded,np
from pathlib import Path
import json
def main():
    Wdir=Path(__file__).parent;src=json.loads((Wdir/'B6-3111-split.json').read_bytes())
    ts=Exact(tuple(src['grading']),7,True);Y={};zero=(0,0,0)
    for ds,js,ab in src['terms']:
        d=tuple(ds);cs,ix=ts.indices(d,zero)
        if d not in Y:Y[d]=np.zeros((len(cs),2),np.int64)
        Y[d][ix[tuple(js)]]=ab
    for d,x in Y.items():
        for o in ts.roots:
            y=np.zeros((len(ts.indices(d,roots[o])[0]),2),np.int64);assert bounded(x)<2**30
            for i in range(4):
                _,_,(r,c,v)=ts.link(d,zero,o,i)
                vv=centered(v.astype(np.int64))
                assert 4*bounded(vv)*bounded(x)*int(np.bincount(r).max(initial=0))<2**62
                np.add.at(y,r,vv[:,None]*x[c])
            assert not np.any(y)
    a=zero;out=Y;bounds=[]
    for o in range(8):
        out=ts.apply(a,out,o);a=add(a,weight[o])
        bounds.append(max((bounded(z) for z in out.values()),default=0))
    assert bounds[-1]==0
    receipt=dict(invariant_degrees=len(Y),primal_cycles=src['cycles'],dual_dimension=src['dual_kernel'],successive_charge_maxima=bounds)
    (Wdir/'B6-3111-dual-check.json').write_text(json.dumps(receipt,indent=1)+'\n');print(receipt)
if __name__=='__main__':main()
