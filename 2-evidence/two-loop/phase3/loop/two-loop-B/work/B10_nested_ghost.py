"""Independent rank-three Haar benchmark on the complete two-arc ghost and three-form sewing."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from math import prod
from random import Random
from pathlib import Path
from time import perf_counter
import json
import B10_ghost_worldline as heat
import B10_ghost_projective as strict
from B10_ghost_sew import W,app,partial,contraction as two_normal
from B10_nested_quadrature import legendre,mean

@cache
def weight(a,b):
    n=max(1,(a+b+1)//2);v=[Q(2)]*a+[Q(-2*b)]
    ring=mean(legendre(n),v)
    assert ring==2*sum((Q(1,j) for j in range(1,a+1)),Q())-Q(2*b,a+1)
    return ring

@cache
def singlet(m,pairs):
    axes=[0]*6
    poly={}
    for js in product(range(11),repeat=len(pairs)):
        for (a,b),j in zip(pairs,js):axes[a]=axes[b]=j
        t=tuple(axes)
        # Haar projection of the two repeated distinguished polarization indices, both in e6+i e8.
        z=Q(3*app(t,m,6)-sum(app(t,m,n) for n in (8,9,10)),3)
        key=js.count(8)+js.count(10),js.count(9)
        poly[key]=poly.get(key,Q())+z
    assert sum(poly.values())==0
    return sum(v*weight(*k) for k,v in poly.items())

def main():
    start=perf_counter();count=nonzero=0
    for m in range(3):
        for pairs,_ in partial(tuple(range(6))):
            r=singlet(m,pairs)
            # A single Wick pairing may have virtual routing rank three. Only a full two-routing polynomial obeys the transfer.
            count+=1;nonzero+=bool(r)
    rng=Random(1019);routing=0
    for case in range(18):
        dirs=[(rng.randrange(-3,4),rng.randrange(-3,4)) for _ in range(6)]
        means=[rng.randrange(-3,4) for _ in dirs]
        K=((3+case,1),(1,2+case%4))
        def cov(i,j):
            return sum(dirs[i][r]*K[r][s]*dirs[j][s] for r,s in product(range(2),repeat=2))
        for m in range(3):
            resid=sum((singlet(m,p)-Q(2,3)*two_normal(m,p))*
               prod(cov(i,j) for i,j in p)*prod(means[i] for i in others)
               for p,others in partial(tuple(range(6))))
            assert not resid
            routing+=1
    counter=((0,1),(2,3),(4,5))
    difference=singlet(0,counter)-Q(2,3)*two_normal(0,counter)
    assert difference
    # Supply the same fully contracted external tensor to the two independent integral evaluators.
    heat.contraction=singlet;strict.contraction=singlet
    coord=[sum(heat.run(m)) for m in range(3)]
    projective=[sum(map(Q,strict.run(m)[0])) for m in range(3)]
    assert coord==projective
    both=2*sum(coord);signed=-both/(2*12**4)
    assert both==Q(2,3)*Q(496,935794913625)
    dest=W/'B10-nested-ghost.json'
    src=(Path(__file__),W/'B10-nested-quadrature.json',W/'B10-ghost-worldline.json',W/'B10-ghost-projective.json',W/'B10_ghost_sew.py')
    dest.write_text(json.dumps(dict(Haar_three_normal_multipole='second transverse tensor moment of the two external fluxes',
        pair_records=count,nonzero_pair_records=nonzero,rank_two_integrand_checks=routing,
        single_pair_unconstrained_difference=str(difference),one_order=list(map(str,coord)),both_orders=str(both),
        signed_four_vertex_units=str(signed),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(count,nonzero,coord,both,signed,round(perf_counter()-start,2),sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    main()

