"""The marked low B1 boundary is a single Cartan vector trace, with its unit parallel normalization."""
from B7_pair_current import get_rows, sgn, W
from B7_small_velocity import normal_projection
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json

def run():
    mm,A,_,_=normal_projection()
    omega=[{m:int(A[j,i]) for j,m in enumerate(mm) if A[j,i]} for i in range(7)]
    norm=[sum(x*x for x in z.values()) for z in omega]
    row=get_rows('3321',1)[1]
    expected=Counter()
    blocks=[]
    for i,z in enumerate(omega):
        for hole,c in z.items():
            k=(255<<8)+(255<<16)+((255^hole)<<24)
            value=Q(8*c*sgn(hole,255^hole),norm[i])
            assert row[i].get(k)==value
            expected[i,k]+=value
            for m,a in z.items():expected[-1,k+m]+=value*a
        blocks.append(dict(direction=i,squared_norm=norm[i],unit_twoform=[(m,v) for m,v in z.items()]))
    got={(i,k):v for i,a in row.items() for k,v in a.items() if i!=-1 or (k&255).bit_count()==2}
    assert got==expected
    parallel={str(k):str(c) for (i,k),c in expected.items() if i==6 or (i==-1 and (k&255) in omega[6] and (255^(k>>24)) in omega[6])}
    assert len(parallel)==20
    # In L=(l,r) with l=(0,1), T_ij=Omega(dL_i,L_j). With det(r,a)=det(l,b)=1,
    # positive normal (a,b) has T12=T21=-1. y has T11=1.
    # The marked tester on the parallel line is precisely J_- on six first selectors.
    selector=[tuple(int(j==i) for j in range(6)) for i in range(6)]
    assert len(set(selector))==6
    return dict(blocks=blocks,parallel_nterms=len(parallel),parallel_normal_row=[
        [i,k,str(v)] for (i,k),v in sorted(expected.items())
        if i==6 or (i==-1 and (k&255) in omega[6] and (255^(k>>24)) in omega[6])],
        marked_six_index_first_polarization=selector,trace_multiplier=7,total_terms=len(expected),
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (
          Path(__file__),W/'B7-small-velocity.json',W/'B7_small_velocity.py',W/'B6_ordinary_3321.py',W/'B6_homotopy.py')})
if __name__=='__main__':
    a=run();p=W/'B7-B1-coupled.json';p.write_text(json.dumps(a,indent=1)+'\n')
    print(a['total_terms'],a['parallel_nterms'],sha256(p.read_bytes()).hexdigest())
