"""Determine exact algebraic image on the canonical pure-spinor chart."""
import clifford_exact as p
from itertools import combinations
bi=p.make_bilinear({0:1,7:1})
indices=list(combinations(range(11),4))
W=[0,1,2,3,4,5,10]
bad=[];projected=[];bad_spin=[]
for inds in indices:
    r=p.rmatrix({inds:1},bi)
    for a,b in [(6,7),(8,9)]:
        val=[r[k][a]+p.I*r[k][b] for k in range(11)]
        if any(x!=0 for x in val):bad.append((inds,(a,b)))
    projected.append([r[a][b] for a,b in combinations(W,2)])
    acted=[p.ZI() for _ in range(32)]
    for a,b in combinations(W,2):
        for m in (0,7):
            n,z=p.apply((a,b),m);acted[n]+=r[a][b]*z
    if any(x!=0 for x in acted):bad_spin.append(inds)
print('nonzero action on annihilator',len(bad),bad[:5])
print('nonzero projected action on spinor',len(bad_spin),bad_spin[:5])
norm=p.ZI()
for m in (0,7):
    n,z=p.apply((1,3,5),m)
    if n in (0,7):norm+=z
print('Spin7 norm',norm)
assert not bad and not bad_spin and norm!=0
# Rank over Q(i) can be lower-bounded exactly modulo 101, i -> 10.
rows=[[ (z.a+10*z.b)%101 for z in row] for row in projected]
basis={};chosen=[]
for idx,row in enumerate(rows):
    v=row[:]
    for k,b in sorted(basis.items()):
        x=v[k];v=[(u-x*w)%101 for u,w in zip(v,b)]
    j=next((k for k,z in enumerate(v) if z),None)
    if j is not None:
        t=pow(v[j],-1,101);basis[j]=[t*z%101 for z in v];chosen.append(indices[idx])
print('projected rank',len(basis),'generators',chosen)
import json
report={'flux_basis_elements_checked':330,'annihilator_basis':['e6+i e7','e8+i e9'],
        'annihilator_action_zero':not bad,'quotient_vector_indices':W,
        'quotient_spinor_fixed':not bad_spin,'spin7_spinor_norm':str(norm),
        'quotient_image_rank_mod_101':len(basis),'independent_flux_columns':chosen,
        'arithmetic':'Exact Gaussian integers for all zero tests; rank lower bound only over GF(101), i=10',
        'status':'PASS'}
(p.Path(__file__).with_name('curvature-image.json')).write_text(json.dumps(report,indent=2))
