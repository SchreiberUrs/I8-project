"""Check the restoring Young projector on every formal eight-slot coefficient.
Pure fourth powers span the symmetric fourth power of the five-wave child dual."""
from itertools import permutations,product
from fractions import Fraction as Q
from collections import Counter
from math import factorial
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
def detprod(a,b):
    # A bit selects Delta on a tester; absent bits select the same child
    # linear functional on that tester. A swap in one column changes sign.
    return {sum(1<<(v if t else u) for u,v,t in zip(a,b,mask)):(-1)**sum(mask) for mask in product(range(2),repeat=4)}
def main():
    assert not any((w/f).exists() for w in (W.parent,W.parent.parent) for f in ('STOP','PAUSE'))
    a=(0,2,4,6);b=(1,3,5,7);base=detprod(a,b);both=Counter()
    for mask in product(range(2),repeat=4):
        p=tuple(v if t else u for u,v,t in zip(a,b,mask));q=tuple(u if t else v for u,v,t in zip(a,b,mask));s=(-1)**sum(mask)
        for left in permutations(p):
            for right in permutations(q):
                for k,v in detprod(left,right).items():both[k]+=v*s
    assert len(both)==70
    norms=16*factorial(4)**2
    for k in both:assert Q(both[k],norms)==Q(5,16)*base.get(k,0)
    # The isotropic m-row fibre with first active row rank d is counted
    # by its projected rank h in the nondegenerate quotient of dimension
    # 12-2d. Isotropic h-planes have dimension h(N-h)-h(h-1)/2.
    def dim(m,d):
        N=12-2*d
        return max(h*(N-h)-h*(h-1)//2+m*h+m*d for h in range(min(m,N//2)+1))
    bounds={}
    for m,orbit,g in [(3,7,0),(4,9,1)]:
        vals=[base+dim(m,d) for d,base in [(0,0),(1,13),(2,18)]]
        bounds[m]=dict(fibres=vals,total=max(vals)+orbit+g)
    assert [bounds[m]['total'] for m in (3,4)]==[52,62]
    proof=W/'A0011_fiveplane_gluing.md'
    return dict(formal_monomials=70,original_nonzero=len(base),row_column_summands=norms,restore='16/5',
      numerator_by_Delta_mask=dict(sorted(both.items())),rank_two_counts=bounds,
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),proof)})
if __name__=='__main__':print(json.dumps(main(),indent=1))
