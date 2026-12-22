"""Test the fixed eight-neutral external tensor on the pair-curvature ideal and on the full simple-spinor locus."""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import combinations,product,permutations
from math import gcd
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
import numpy as np
from B10_contact_exact import W,PACK,SEP,D2,sg
from B8_nine_plane_d9 import fmpz_mat

def geom():
    with ZipFile(PACK) as z:H=[tuple(h[:4]) for h in json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]]
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    return H,fx,weights
def quotient(h,v):
    j=next(i for i,q in enumerate(h) if q)
    assert h[j]==1
    return tuple(v[i]-h[i]*v[j] for i in range(4) if i!=j)
def exp(vs):
    return reduce(np.kron,[np.array(v,dtype=object) for v in vs])
def det(h,k,g,l):
    return sum(sg(p)*h[p[0]]*k[p[1]]*g[p[2]]*l[p[3]] for p in permutations(range(4)))
def main():
    start=perf_counter();H,fx,weights=geom()
    left=[];right=[];terms=[]
    for w,row in zip(weights,fx):
        if not w:continue
        pol=[quotient(h,v) for h,v in zip(H,row[2])]
        left.append((w*exp(pol[:4])).tolist());right.append(exp(pol[4:]).tolist())
        terms.append((w,pol))
    T=fmpz_mat(left).transpose()*fmpz_mat(right)
    T=np.array([int(v) for v in T.entries()],dtype=object).reshape((3,)*8)
    # Independent verification is deliberately on a different tensor grouping.
    tensor=sum((w*exp(s).reshape((3,)*8) for w,s in terms),np.zeros(T.shape,dtype=object))
    assert np.array_equal(T,tensor)
    units=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    basis=[[u for u in units if u[next(j for j,z in enumerate(h) if z)]==0] for h in H]
    results=[];witness=None;tot=0
    for i,j in combinations(range(8),2):
        M=np.array([[det(H[i],v,H[j],w) for w in basis[j]] for v in basis[i]],dtype=object)
        C=np.tensordot(M,T,axes=((0,1),(i,j)))
        nz=np.flatnonzero(C)
        tot+=len(nz)
        results.append([i,j,len(nz)])
        if len(nz) and witness is None:
            pos=tuple(map(int,np.unravel_index(nz[0],C.shape)));keep=[k for k in range(8) if k not in (i,j)]
            test=lambda s:sum(s[i][a]*s[j][b]*M[a,b] for a,b in product(range(3),repeat=2))*reduce(lambda x,z:x*z,(s[k][q] for k,q in zip(keep,pos)),1)
            scalar=sum(w*test(s) for w,s in terms);assert scalar==C[pos] and scalar
            witness=dict(pair=[i,j],remaining=keep,coordinate_axes=list(pos),minor_bilinear=M.tolist(),value=str(scalar))
    nz=[int(v) for v in T.flat if v];prim=reduce(gcd,nz,0)
    dst=W/'B10-protected-tensor.json';src=(Path(__file__),PACK,SEP,D2,W/'B10-neutral-killing.json')
    dst.write_text(json.dumps(dict(physical_tensor_shape=list(T.shape),exact_nonzero_entries=len(nz),tensor_content=str(prim),
         tensor_sha256=sha256(('\n'.join(map(str,T.flat))+'\n').encode()).hexdigest(),contracted_pair_nonzeros=results,
         total_nonzero_pair_ideal_coordinates=tot,first_separating_function=witness,
         inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('full',len(nz),'pair',tot,'witness',str(witness)[:125],round(perf_counter()-start,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

