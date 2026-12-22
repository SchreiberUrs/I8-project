"""Highest (4,2,2) component inside the square of the chiral (2,2,2)."""
from functools import cache
from itertools import product
from math import lcm
from pathlib import Path
import json
import numpy as np
from five_quartic_pencil import rref,kernel
from seven_hidden_jet_rotation import sg
from seven_gram_chiral_recoupling import theta_read
from seven_gram_dterm import P


def root_action(state, root, raising):
    # Root 1 is e2-e3 and root 2 is 2e3 in these zero-based label indices.
    steps = ((root,root+1,1),(root+4,root+3,-1)) if root<2 else ((2,5,1),)
    out = {}
    for before,after,sign in steps:
        if raising:
            before,after = after,before
        for s in (0,1):
            a,b = 1 << (2*before+s),1 << (2*after+s)
            for mask,value in state.items():
                if not mask&a or mask&b:
                    continue
                m = mask^a
                t = m|b
                out[t] = out.get(t,0)+sign*sg(a,m)*sg(b,m)*value
    return {m:v for m,v in out.items() if v}


@cache
def weight_space(seed,steps):
    if not any(steps):
        return [((),{seed:1})]
    words = []
    for j in range(3):
        if steps[j]:
            prior = list(steps)
            prior[j] -= 1
            words += [(w+(j,),root_action(v,j,False)) for w,v in weight_space(seed,tuple(prior))]
    masks = sorted({m for _,v in words for m in v})
    if not masks:
        return []
    _,cols = rref([[v.get(m,0) for _,v in words] for m in masks])
    return [words[i] for i in cols]


def highest_basis(ks,hs,seed=63,first=0):
    terms = []
    total = (first,ks,hs)
    for split in product(*(range(q+1) for q in total)):
        rest = tuple(a-b for a,b in zip(total,split))
        for (i,x),(j,y) in product(weight_space(seed,split),weight_space(seed,rest)):
            if i<=j:
                terms.append((i,j,x,y))
    def raises(x,y):
        z = {}
        for root in range(3):
            for v,w in ((root_action(x,root,True),y),(x,root_action(y,root,True))):
                for a,ca in v.items():
                    for b,cb in w.items():
                        # Ordered tensor with a second term for its symmetrization.
                        for key in ((root,a,b),(root,b,a)):
                            z[key] = z.get(key,0)+ca*cb
        return z
    images = [raises(x,y) for i,j,x,y in terms]
    keys = sorted(set().union(*images))
    mat = np.array([[v.get(q,0) for v in images] for q in keys])
    if not keys:
        return terms,np.eye(len(terms),dtype=int).tolist()
    vectors = []
    for v in kernel(mat):
        denom = lcm(*(c.denominator for c in v))
        coeffs = [int(c*denom) for c in v]
        assert not np.any(mat@coeffs)
        vectors.append(coeffs)
    return terms,vectors


def highest(ks,hs,seed=63,first=0):
    terms,vectors = highest_basis(ks,hs,seed,first)
    assert len(vectors)==1
    return terms,vectors[0]


def run():
    terms,coeffs = highest(2,2)
    def vector(v):
        out = np.zeros((1,4096),dtype=np.int64)
        for m,c in v.items():
            out[0,m] = c%P
        return out
    values = []
    for mask in (831,197631):
        value = 0
        for c,(_,_,x,y) in zip(coeffs,terms):
            a,b = vector(x),vector(y)
            g = np.ones((1,1),dtype=int)
            value += c*(theta_read(a,g,mask,b)[0]+theta_read(b,g,mask,a)[0])
        values.append(value%P)
    a,b = values
    minors = [(253*b-505*a)%P,(378*b-756*a)%P]
    result = dict(ordered_roots=['e2-e3','2e3'],seed=63,dimension=len(terms),
                  rank=len(terms)-1,words=[(i,j,c) for (i,j,_,_),c in zip(terms,coeffs) if c],
                  values=values,comparisons=minors)
    print(result,flush=True)
    Path(__file__).with_name('seven-gram-rectangle-hook-fibre.json').write_text(json.dumps(result))


if __name__=='__main__':
    run()
