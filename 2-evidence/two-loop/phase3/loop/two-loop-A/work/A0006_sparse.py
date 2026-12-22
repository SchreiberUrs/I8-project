"""Hard-chart unit tests, lower pole census, terminal and species selection costs."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations,permutations,product
from math import prod
import json
from A0005_pilot import wedge_minor_derivatives
from A0006_seven_markings import PTS


def blocks(n):
    parts=[]
    def rec(i):
        if i==n:
            yield tuple(parts);return
        for j in range(len(parts)):
            parts[j]|=1<<i
            yield from rec(i+1)
            parts[j]^=1<<i
        parts.append(1<<i);yield from rec(i+1);parts.pop()
    yield from rec(0)


def units():
    sums=[tuple(sum(PTS[i][j] for i in range(7) if m>>i&1) for j in range(2)) for m in range(128)]
    assert sums[0]==sums[-1]==(0,0) and all(v!=(0,0) for v in sums[1:-1])
    dets=[x*b-y*a for i,(x,y) in enumerate(sums[1:-1],1) for j,(a,b) in enumerate(sums[1:-1],1)
          if i<j and not (i&j) and (i|j)!=127]
    assert min(map(abs,dets))==8 and len(dets)==903
    for change in (1,2,3,5,7,19,37,83):
        plus=[x+change*y for x,y in sums]
        if 0 in plus[1:-1]:continue
        tau=[sum(F(sums[i][1]**2,plus[i]) for i in P) for P in blocks(7) if len(P)>=3]
        if all(tau):break
    else:raise AssertionError
    return dict(proper_sums=126,disjoint_block_determinants=len(dets),minimum_determinant=8,
                plus_covector=[1,change],all_vertex_partitions=len(tau),minimum_tau=str(min(map(abs,tau))))


def lower_trees():
    # On removing the globally liftable quartic directions only 5,3,3 at two edges.
    count=Counter()
    for p in blocks(7):
        sizes=sorted(m.bit_count() for m in p)
        if sizes==[2,2,3]:count['central_quintic']+=1
        if sizes==[1,2,4]:count['central_cubic']+=1
    assert count==dict(central_quintic=105,central_cubic=105)
    return dict(double=dict(count),single_pair=21,single_triple=35)


def terminal():
    z=wedge_minor_derivatives(0,1)
    def perm(key,p):
        ex,t=key;v=[0]*12
        for j,c in enumerate(ex):v[4*p[j//4]+j%4]=c
        return tuple(v),4*p[t//4]+t%4
    reps={}
    for k,c in z.items():
        orbit={perm(k,p) for p in permutations(range(3))}
        assert all(z[q]==c for q in orbit)
        reps[min(orbit)]=len(orbit)
    # For physical f already of GL(3) type det^2, every row permutation leaves it invariant.
    down=set()
    for e,t in z:
        for q in product(*(range(c+1) for c in e)):down.add((q,-1));down.add((q,t))
    return dict(full_terms=len(z),terminal_row_permutation_reads=len(reps),
                orbit_sizes=dict(Counter(reps.values())),all_submonomials=len(down))


def charge_filter():
    # Ordered, oriented component-space cubic size before individual CJS tensors.
    phys=55+120+640;pos=11+64;neg=pos
    dimensions={0:phys,1:pos,-1:neg}
    counts={}
    for target in (-1,0,1):
        combos=[t for t in product(dimensions,repeat=3) if sum(t)==target]
        counts[target]=dict(ordered_gh_patterns=len(combos),
            nominal_cubic_components=sum(prod(dimensions[q] for q in t) for t in combos))
    return dict(propagating_transverse=[phys,neg,pos],ghost_charge_counts=counts,
                formal_trace_component_slots=phys+pos+neg,one_route_reuse=3**8-2**8+3*3**8+2**8,
                separate_routes=3*(3**8-2**8)+3*3**8+2**8,
                single_all_positions=5040,mixed_322_ordered_mod_graph_symmetry=1260,
                mixed_322_unordered_assignments=105)


if __name__=='__main__':
    print(json.dumps(dict(units=units(),lower=lower_trees(),terminal=terminal(),routing=charge_filter()),indent=2))
