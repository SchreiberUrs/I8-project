"""Check the normal wall transfer matrix against explicit seven-leg little rotations:
compare every single-flavour exterior minor at the three admissible degrees."""
import A0011_wall_normal_symbol as a
from A0011_velocity_source import make
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import numpy as np,json
def main():
    a.controls();A=(0,3,6);n=[Q(2,3)]*3+[-2,0,0,0]
    # Independent, leg-dependent trace-free little rotations leave each
    # momentum unchanged. In the ordinary tester they act by the inverse.
    H=[np.array([[i-2,i+1],[4-i,2-i]],object) for i in range(7)]
    HH=np.zeros((14,14),object)
    for i,h in enumerate(H):HH[2*i:2*i+2,2*i:2*i+2]=h
    alt=make(a.columns,[('    assert sum(n)==0','    D=[d+b@h for d,b,h in zip(D,bs,H0)]\n    assert sum(n)==0')],dict(H0=H))
    C,D,*_=a.columns(A,n);V,E,*_=alt(A,n);assert np.array_equal(V,C);dd=E-D+HH@C
    count=nonzero=0
    for w in range(256):
        ids=list(a.low.word_ids(w));k=len(ids)-6
        if k not in (0,1,2):continue
        for ss in combinations((6,7),k):
            cols=[0,1,2,3,4,5,*ss];ix=np.ix_(ids,cols)
            assert not a.ddet(C[ix],dd[ix]),(w,ss)
            if a.ddet(C[ix],(HH@C)[ix]):nonzero+=1
            count+=1
    assert nonzero and count==252
    return dict(checked=count,nonzero_separate_gauge_variations=nonzero,
      inputs={p.name:a.digest(p) for p in (Path(__file__),a.W/'A0011_wall_normal_symbol.py',a.W/'A0011-wall-normal-symbol.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
