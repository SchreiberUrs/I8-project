"""Derive the pure tangent graviton Fock wave from the released free CJS charges."""
from fractions import Fraction as Q
from itertools import combinations
from time import perf_counter
import json,sys
import physical_gravitino_cut
from flint import fmpq_mat
from A0012_top_waves import G
from A0013_angular_transfer import controls

def forms(surface=8):
    p={0:1};s=10;nr=4
    labels=(1,2,3,4,6,7,8,9,10)
    pars=[j for j in range(32) if G['q_even'](p,{j:1},{(nr,nr):1},{})]
    assert len(pars)==8
    start=({(nr,nr):1},{})
    states={0:start}
    for mask in range(1,256):
        j=(mask&-mask).bit_length()-1
        parent=states[mask^(1<<j)]
        if mask.bit_count()%2:
            v=G['q_even'](p,{pars[j]:1},*parent)
            states[mask]={k:x for k,x in v.items() if k[0] in labels}
        else:
            h,c=G['q_odd'](p,{pars[j]:1},parent)
            states[mask]=({k:x for k,x in h.items() if all(a in labels for a in k)},
                          {k:x for k,x in c.items() if not k&33})
    def decode(deg,H):
        masks=[m for m in states if m.bit_count()==deg]
        def items(w):
            return {**{('h',*k):a for k,a in w[0].items()},**{('c',k):a for k,a in w[1].items()}}
        v=items((H,{}));cols=[items(states[m]) for m in masks]
        idx=sorted(set(v).union(*cols))
        M=fmpq_mat([[str(z.get(x,0)) for z in cols] for x in idx])
        a=fmpq_mat([[str(v.get(x,0))] for x in idx])
        R,rank=M.transpose().rref();assert rank==len(masks)
        independent=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(rank)]
        x=fmpq_mat([[M[i,j] for j in range(rank)] for i in independent]).solve(fmpq_mat([[a[i,0]] for i in independent]))
        assert M*x==a
        return {m:Q(str(x[i,0])) for i,m in enumerate(masks) if x[i,0]}
    l=9-surface;assert 1<=l<=6
    directions=[a for j in range(1,1+l//2) for a in (j,j+5)]+([10] if l%2 else [])
    H={(i,G['dual'](i)):7*int(i in directions)-l for i in (1,2,3,6,7,8,10)}
    vec=decode(2,{(4,s):1,(s,4):1})
    h=decode(4,H)
    other=decode(6,{(9,s):1,(s,9):1})
    # Use four ordered symplectic pairs with a common coefficient on the vector.
    pairs=[[j for j in range(8) if m>>j&1] for m in vec]
    order=sum(pairs,[]);assert sorted(order)==list(range(8))
    factors={j:Q(1) for j in range(8)}
    for m,(a,b) in zip(vec,pairs):factors[a]=vec[m]
    def convert(z):
        out={}
        for mask,value in z.items():
            ith=[i for i,j in enumerate(order) if mask>>j&1]
            ix=[order[i] for i in ith]
            cnt=sum(x>y for i,x in enumerate(ix) for y in ix[i+1:])
            q=value*(-1)**cnt
            for j in ix:q/=factors[j]
            out[sum(1<<i for i in ith)]=str(q)
        return out
    return dict(parameter_masks=pars,ordered_creation_pairs=pairs,vector=convert(vec),
                pure_tangent_traceless=convert(h),dual_vector=convert(other))
if __name__=='__main__':
    controls();st=perf_counter();d=forms(int(sys.argv[1]) if len(sys.argv)>1 else 8);print(json.dumps(dict(**d,seconds=perf_counter()-st),indent=2))
