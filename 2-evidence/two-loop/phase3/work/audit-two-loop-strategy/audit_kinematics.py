"""Independent integral character, Mandelstam and transverse-form checks for P6.
The three calculations use no project modules, flag matrices or amplitude tables.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod
import json

def plus(x,y):
    return tuple(a+b for a,b in zip(x,y,strict=True))

def tensor(a,b):
    result = Counter()
    for i,ci in a.items():
        for j,cj in b.items():
            result[plus(i,j)] += ci*cj
    return result

def wedge(weights,k):
    return Counter(tuple(map(sum,zip(*chosen,strict=True))) for chosen in combinations(weights,k))

def sl4(weight):
    return tuple(x-weight[3] for x in weight[:3])

def six_wave_singlets():
    # (2^k) Schur functor = wedge^k F squared - wedge^(k+1) F wedge^(k-1) F.
    # Project to the trivial character by the Weyl denominator constant term.
    fundamentals = [sl4(tuple(int(i==j) for i in range(4))) for j in range(4)]
    rho = (3,2,1,0)
    alternatives = {}
    for name,sign in (("IIA",-1),("IIB",1)):
        weights = fundamentals+[tuple(sign*x for x in a) for a in fundamentals]
        out = []
        for k in (2,4,6):
            w = wedge(weights,k)
            character = tensor(w,w)
            character.subtract(tensor(wedge(weights,k+1),wedge(weights,k-1)))
            n = 0
            for p in permutations(range(4)):
                sgn = (-1)**sum(i>j for i,j in combinations(p,2))
                need = sl4(tuple(x-rho[p[i]] for i,x in enumerate(rho)))
                n += sgn*character[need]
            out.append(n)
        alternatives[name] = out
    assert alternatives == {"IIA":[2,7,2],"IIB":[1,15,1]}
    return alternatives

def add_poly(terms):
    z = Counter()
    for c,v in terms:
        for x,y in v.items():
            z[x] += c*y
    return {x:y for x,y in z.items() if y}

def times(a,b):
    out = Counter()
    for i,ci in a.items():
        for j,cj in b.items():
            out[tuple(sorted(i+j))] += ci*cj
    return {x:y for x,y in out.items() if y}

def cube(a):
    return times(a,times(a,a))

def pairings(labels):
    if not labels:
        yield ()
        return
    i,*others = labels
    for k,j in enumerate(others):
        for rest in pairings(others[:k]+others[k+1:]):
            yield ((i,j),)+rest

def kinematic_identity():
    # Work over the entire linear Mandelstam space, before any dimension-specific Gram relation.
    labels = range(6)
    pairs = list(combinations(range(5),2))
    s = {key:{(i,):1} for i,key in enumerate(pairs[:-1])}
    s[pairs[-1]] = add_poly([(-1,p) for p in s.values()])
    for i in range(5):
        s[i,5] = add_poly([(-1,s[tuple(sorted((i,j)))]) for j in range(5) if j!=i])
    assert all(not add_poly([(1,s[tuple(sorted((i,j)))]) for j in labels if j!=i]) for i in labels)
    k_terms = [(-2,cube(v)) for v in s.values()]
    for triple in combinations(labels,3):
        lin = add_poly([(1,s[pair]) for pair in combinations(triple,2)])
        k_terms.append((1,cube(lin)))
    k = add_poly(k_terms)
    h_terms = []
    for p,q,r in pairings(list(labels)):
        h_terms.append((1,times(s[p],times(s[q],s[r]))))
    haf = add_poly(h_terms)
    assert k and not add_poly([(1,k),(6,haf)])
    spinors = ((3,0),(0,3),(3,9),(-1,-8),(-4,-5),(-1,1))
    signs = (1,1,1,-1,-1,-1)
    def angle(i,j):
        a,b = spinors[i]
        c,d = spinors[j]
        return a*d-b*c
    def val(i,j):
        return signs[i]*signs[j]*angle(i,j)**2
    assert all(sum(signs[i]*spinors[i][a]*spinors[i][b] for i in labels)==0
               for a,b in combinations((0,0,1,1),2))
    h_value = sum(prod(val(*ij) for ij in matching) for matching in pairings(list(labels)))
    assert h_value == -47781576 and angle(0,1) == 9 and signs[2]*signs[3]*angle(2,3) == 15
    return {"independent_Mandelstam_coordinates":9,"perfect_matchings":len(h_terms),
            "polynomial_hafnian_terms":len(haf),"K_over_hafnian":-6,"fixture_hafnian":h_value}

def four_hard():
    s4 = list(permutations(range(4)))
    dim = [Fraction(sum((sum(i==pi[i] for i in range(4))-1)**j for pi in s4),24) for j in range(5)]
    assert dim[:4] == [1,0,1,1]
    # Form block with neither q nor qbar must be hit by at least one transverse axis.
    # A block with both forbids at most one pair of transverse axes. A block with
    # exactly one permits all pairs. Count possible four-planes in every boost pattern.
    axes = range(8)
    frames = [set(p) for p in combinations(axes,2)]
    all_frames = (1<<len(frames))-1
    hits = set()
    forbids = {all_frames}
    for k in range(1,5):
        for v in combinations(axes,k):
            hits.add(sum(1<<i for i,fr in enumerate(frames) if fr.intersection(v)))
    for i in range(len(frames)):
        forbids.add(all_frames^(1<<i))
    minima = {}
    for a,b,c,d in product(range(5),repeat=4):
        # a: qbar only, b: q only, c: both, d: neither
        if a-b != 2 or a+b+c+d != 4:
            continue
        allowed = {all_frames}
        for options in [hits]*d+[forbids]*c:
            allowed = {v&w for v in allowed for w in options}
        smallest = min(x.bit_count() for x in allowed)
        assert smallest > 0
        minima[f"{a},{b},{c},{d}"] = smallest
    assert len(minima) == 4
    return {"S4_standard_tensor_invariants_through_4":list(map(int,dim)),"form_frame_lower_bounds":minima}

if __name__ == "__main__":
    print(json.dumps({"spectator_multiplicities":six_wave_singlets(),
                      "six_particle_fixture":kinematic_identity(),"four_hard":four_hard()},indent=2))
