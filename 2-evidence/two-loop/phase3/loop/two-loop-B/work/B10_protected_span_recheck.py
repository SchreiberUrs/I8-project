"""Explicit unisolvent protected backgrounds, equal-momentum Bose projection and a rational missing component."""
from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import combinations,product
from math import prod
from pathlib import Path
import json
from B10_protected_tensor import W,geom,quotient,det
from B8_nine_plane_d9 import fmpz_mat
from flint import nmod_mat
def simplex(m):
    return [(a,b,c,m-a-b-c) for a in range(m+1) for b in range(m-a+1) for c in range(m-a-b+1)]
def main():
    prior=W/'B10-protected-span.json';result=json.loads(prior.read_bytes())
    H,fx,weights=geom();take=result['common_line_polynomial']['row_indices']
    coords=list(product(range(3),repeat=8))
    probes=[coords[i] for i in take];qset=simplex(8)
    rows=[]
    for q in qset:
        v=[quotient(h,q) for h in H]
        rows.append([prod(x[c] for c,x in zip(r,v)) for r in probes])
    red,rank=nmod_mat(rows,1009).transpose().rref()
    assert rank==153
    I=[next(j for j in range(red.ncols()) if red[i,j]) for i in range(rank)]
    m=int(fmpz_mat([rows[j] for j in I]).det());assert m
    units=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    exc=[]
    for i in (0,2):
        h=H[i];k=next(j for j,x in enumerate(h) if x)
        ix=[j for j in range(4) if j!=k]
        for a,b in combinations(ix,2):
            # All other rays contain the common line h. The two h-pivot rays
            # may be chosen independently. Take their antisymmetric components.
            s=[h if t not in (i,i+1) else units[a] if t==i else units[b] for t in range(8)]
            assert all(det(H[r],s[r],H[t],s[t])==0 for r,t in combinations(range(8),2))
            assert all(any(quotient(h0,x)) for h0,x in zip(H,s))
            exc.append([i,i+1,a,b])
    pair=(0,2)
    val=Q()
    for w,row in zip(weights,fx):
        if not w:continue
        a=list(row[2][:8])
        for x,y in product(range(2),repeat=2):
            s=a.copy()
            if x:s[0],s[1]=s[1],s[0]
            if y:s[2],s[3]=s[3],s[2]
            val+=Q(w,4)*det(H[0],s[0],H[2],s[2])*prod(quotient(H[k],s[k])[0] for k in (1,3,4,5,6,7))
    assert val
    dst=W/'B10-protected-span-recheck.json';src=(Path(__file__),prior,W/'B10-protected-tensor.json')
    dst.write_text(json.dumps(dict(common_spinor_rational_sites=[qset[i] for i in I],
      physical_evaluation_minor=str(m),physical_evaluation_minor_residues={str(p):m%p for p in (1009,1013,65537)},
      exceptional_ordered_rays=exc,Bose_projected_separating_read=str(val),
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('sites',len(I),'minor mod 1009',m%1009,'additional rays',len(exc),'Bose separating mod 1009',val.numerator*pow(val.denominator,-1,1009)%1009,
          sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

