"""Exact physical all-graviton read of the eight homogeneous sextic directions."""
import B5_sixplane_11_sizes
import seven_exact_sextic_read as V
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
root=Path(__file__).resolve().parents[3]/'work'/'two-loop'/'chi9-seven'
def central(L,R):
    zz=json.loads((root/'CENTRAL-SEXTIC-PRESENTATION.json').read_text())
    arr=V.vectors(L,R,(0,1));ps=[V.A.D.pp(L,i) for i in range(6)]
    ss=np.array([V.A.S.pf(a+b) for a in ps for b in ps],dtype=object);out=[]
    for tab in zz['level_four_patterns']:
        y=np.ones(720,dtype=object)
        for k,tag in tab:y*=ss[V.C.pm(tuple(tag))] if k=='s' else arr[k][V.C.pm(tuple(tag))]
        out.append(sum(y))
    mat=np.array([[Q(x) for x in row] for row in zz['coefficient_matrix']],dtype=object)
    return (-np.array(out,dtype=object)@mat[:,:8]).tolist(),out
def frame(dots,softscale=1):
    L=np.zeros((4,12),object);R=np.zeros((2,12),object)
    for i,(a,b) in enumerate(dots):
        L[0 if i<3 else 1,2*i]=1
        L[2:,2*i+1]=(a,b) if i<3 else (a*softscale,b*softscale)
    R[0,[7,9]]=[1,-1];R[1,[9,11]]=[1,-1]
    J=V.J.K.Ji
    assert not np.any(L@J@L.T) and not np.any(L@J@R.T) and not np.any(R@J@R.T)
    return L,R
def run():
    a=[(1,0),(0,1),(-1,-1),(2,1),(-1,1),(-1,-2)]
    vals,rows=central(*frame(a));print('unit hard minor',list(map(str,vals)),'nonzero features',[(j,str(z)) for j,z in enumerate(rows) if z],flush=True)
    for s in (2,3):
        u,_=central(*frame(a,s));print('scaled dotted soft',s,list(map(str,u)),flush=True)
    return vals
if __name__=='__main__':run()
