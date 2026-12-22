"""Check the tenth plane datum of each relative word from polynomial charge actions.
No section or physical plane/flux overlap is used. The first nine exact rows are
in saturation.py. Two fixtures suffice here: a comparison row and the extra row.
"""
from functools import lru_cache
from itertools import combinations,permutations
from math import factorial,prod
from collections import Counter
import json
import sys
import numpy as np
from flint import fmpz_mat as Z
from global_bound import NINE, D4, AUDIT, HERE, read
from saturation import table

def sign(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])

def calculate(waves,words):
    h=list(dict.fromkeys(tuple(t)+(0,) for t in waves))
    ids=[h.index(tuple(t)+(0,)) for t in waves]
    perm=np.array(sorted(set(permutations(ids))),dtype=np.intp)
    mult=prod(factorial(v) for v in Counter(ids).values())
    n=len(h); basis=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    u=basis[4]
    pairs=list(combinations(range(4),2))
    two=list(combinations(range(6),2))
    @lru_cache(None)
    def vol(*v):
        return int(Z([list(x) for x in v]).det())
    # q_c applied to h wedge u is the covector vol(c,h,u,-).
    X=[[[vol(basis[s],basis[t],v,u,e) for e in basis] for s,t in pairs] for v in h]
    one=np.array([[[sum(a*b for a,b in zip(x,p)) for x in row] for p in h] for row in X],dtype=np.int64)
    assert 2*int(np.abs(one).max())**2<2**63
    forms=[(0,)*15]; indices={forms[0]:0}
    def intern(vals):
        key=tuple(int(x) for x in vals)
        if key not in indices:
            indices[key]=len(forms);forms.append(key)
        return indices[key]
    single=np.zeros((n,)*4,dtype=np.int64);double=np.zeros((n,)*3,dtype=np.intp)
    pair_id=np.zeros((n,)*4,dtype=np.intp)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    single[i,j,k,l]=vol(h[i],u,h[j],h[k],h[l])
                    pair_id[i,j,k,l]=intern(one[i,j,v]*one[k,l,w]-one[i,j,w]*one[k,l,v] for v,w in two)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                values=[]
                for v,w in two:
                    s,t=pairs[v]
                    def turned(m):
                        # Ordered ghost-pair coefficient on the tester, including exterior ordering.
                        return tuple(X[m][w][s]*basis[t][a]-X[m][w][t]*basis[s][a] for a in range(5))
                    values.append(vol(h[i],turned(i),h[j],u,h[k])+vol(h[i],u,h[j],turned(j),h[k]))
                double[i,j,k]=intern(values)
    wedge=[(i,j,two.index(tuple(sorted(set(range(6))-set(p)-set(q)))),sign(p+q+tuple(sorted(set(range(6))-set(p)-set(q)))))
           for i,p in enumerate(two) for j,q in enumerate(two) if set(p).isdisjoint(q)]
    @lru_cache(None)
    def triple(i,j,k):
        x,y,z=forms[i],forms[j],forms[k]
        return sum(s*x[a]*y[b]*z[c] for a,b,c,s in wedge)
    out=[]
    for w in words:
        nv=2*(len(w)-12); nd=(6-nv)//2
        # All three singleton brackets must survive. Bound the products computed in int64.
        assert int(np.abs(single).max())**3<2**63
        scalar=np.ones(len(perm),dtype=np.int64)
        for j in range(3):
            off=nv+nd+3*j
            scalar*=single[perm[:,6+j],*(perm[:,i] for i in w[off:off+3])]
        ix=np.flatnonzero(scalar)
        p=perm[ix];actors=[]
        for i in range(0,nv,2):
            actors.append(pair_id[p[:,i],p[:,w[i]],p[:,i+1],p[:,w[i+1]]])
        for i in range(nd):
            actors.append(double[p[:,nv+2*i],p[:,nv+2*i+1],p[:,w[nv+i]]])
        value=0
        for ids0,v in zip(zip(*actors),scalar[ix]):
            if all(ids0):value+=int(v)*triple(*sorted(ids0))
        out.append(mult*value)
    return out

def run():
    data=read(D4,"d4-inputs/true-global-contact-basis.json")
    manifest=table(AUDIT,"rank4-input/full-exact-rank4-seeds.txt")
    archived=table(AUDIT,"rank4-input/full-exact-rank4-values.txt")[0]
    shift=manifest.index(data["scalar_basis"][0])
    gs=data["scalar_basis"]+[r['word'] for r in data['columns']]
    pos=list(range(shift,shift+9))+[r['id']+9*(r['id']>=shift) for r in data['columns']]
    assert [manifest[i] for i in pos]==gs
    counts,vectors,_=json.loads((HERE/"plane-fixtures.json").read_bytes())[0]
    calibration=calculate([v for c,v in zip(counts,vectors) for _ in range(c)],gs)
    for v,j in zip(calibration,pos):
        assert v==archived[j],(j,v,archived[j])
    soft=json.loads((NINE/"rank4-scalar-fixtures.json").read_bytes())['labels'][0]
    extra=calculate(soft,gs)
    assert not any(extra),extra
    return dict(calibration_count=len(gs),calibration_nonzero=sum(bool(v) for v in calibration),
                calibration_values=calibration,tenth_plane_values=extra,extra_fixture=soft,
                relative_columns=len(data['columns']))

if __name__=="__main__":
    result=run()
    path=HERE/"plane-zero.json"
    if "--write" in sys.argv:path.write_text(json.dumps(result,indent=1)+"\n",encoding="utf-8")
    else:assert json.loads(path.read_bytes())==result
    print("All 428 raw volume columns agree on the calibration and vanish on the extra four-plane fixture.")

