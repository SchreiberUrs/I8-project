"""Leading scalar-label constraints from rotation on independent hard four-spans."""
from pathlib import Path
import json
from itertools import combinations
import numpy as np
from B5_fourspan_second import R,scale,matrices,apply,harmonic
from B5_sixplane_11_sizes import ARCH
import seven_gram_mass_basis as G
import seven_corner_terminal_rank as E
from geometric_trace_map import rr,det
P=1009
def frame(seed):
    rng=np.random.default_rng(seed)
    la=rng.integers(0,P,(2,7));a,ci,_=rr(la,P)
    if len(ci)!=2:return frame(seed+10000)
    free=[i for i in range(7) if i not in ci]
    ti=np.zeros((2,7),dtype=np.int64);ti[:,free]=rng.integers(0,P,(2,5))
    ti[:,ci]=-ti[:,free]@a[:,free].T%P
    assert not np.any(la@ti.T%P)
    return [(la[0,i]*la[1,j]-la[0,j]*la[1,i])*(ti[0,i]*ti[1,j]-ti[0,j]*ti[1,i])%P for i,j in E.edges]
def main():
    _,I,D,ID,_,_,_=R.family()
    results=[]
    for n,deg,z in [(4,6,I),(12,10,ID)]:
        w=apply(scale(z),*matrices()[0])
        v=harmonic({m:x for m,x in w.items() if m.bit_count()==deg},deg,3)
        print('scalar spin',n,len(v),[(m,v[m]) for m in sorted(v)[:1]],flush=True)
        results.append(bool(v))
    words=json.loads((ARCH/'seven-gram-mass-basis.json').read_bytes())['monomials_zero_based']
    mass=np.array([frame(s) for s in range(321,355)]).T
    cols=[]
    for word in words:
        val=1
        for edge in word:val=val*mass[E.emap[E.edges.index(tuple(edge))]]%P
        cols.append(val.sum(axis=0)%P)
    mat=np.array(cols,dtype=np.int64)
    _,cs,rs=rr(mat,P);d=det(mat[np.ix_(rs,cs)],P)
    print('scalar 4D rank',len(cs),int(d),rs,cs,'lower equations',len(cs)*sum(results),flush=True)
    return len(cs)*sum(results)
if __name__=='__main__':main()
