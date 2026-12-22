"""Rank-four first-contact kernel of the nine-plane lower angular readings, via Spin(7)."""
from math import prod
from itertools import product,combinations
from functools import cache
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0020_spin_factors import char,dims,conjugate
from A0013_pole_dimensions import weights
from A0020_gale_price_rank import load
from A0013_angular_transfer import controls
def multiplicities(shapes,N,p):
    # The Spin(7) spinor has the eight weights (+-1,+-1,+-1) in doubled coordinates.
    grid=np.array(list(combinations(range(1,(N+1)//2),3)),dtype=np.int64).T
    x,y,z=grid;points=len(x)
    R=np.array([pow(primitive(N,p),k,p) for k in range(N)],np.int64)
    ex=np.array([a*x+b*y+c*z for a,b,c in product((-1,1),repeat=3)])
    el=weights(R[ex%N],8,p);fn=char(np.vstack((el,np.full((1,points),p,dtype=np.int64))))
    w=np.ones(points,np.int64)
    for i in range(3):
        for root in [2*grid[i]]+[2*(grid[i]+s*grid[j]) for j in range(i) for s in (-1,1)]:
            w=w*(1-R[root%N])%p*(1-R[-root%N])%p
    return np.array([int((fn(mu)*w%p).sum())*pow(N**3,-1,p)%p for mu in shapes])
def calculate():
    st=perf_counter();data=load('A0020-gale-rank')['rows'];closed=load('A0020-closed-caps')
    # Column-shaped exterior powers of the eight have a scalar in degrees 0,4,8.
    known={():1,**{(q,):int(q in (4,8)) for q in range(1,9)},(1,1):1,(1,1,1):0,(1,1,1,1):1}
    shapes=sorted(set(tuple(mu) for n,j,m,mu,nu,*_ in data if not j)|set(known))
    bd=max(dims(conjugate(x),8) for x in shapes);grid_degree=max(sum(min(q,8-q) for q in x) for x in shapes)+10
    N=31;assert grid_degree<N
    vals=np.zeros(len(shapes),object);d=1;ps=[]
    for p in primes(N):
        controls();r=multiplicities(shapes,N,p);vals+=d*((r.astype(object)-vals)*pow(d,-1,p)%p);d*=p;ps.append(p)
        if d>2*bd:break
    assert all(0<=v<=bd for v in vals)
    N2=37;p2=next(primes(N2));assert np.array_equal(vals%p2,multiplicities(shapes,N2,p2))
    spin=dict(zip(shapes,map(int,vals)))
    assert all(spin[k]==v for k,v in known.items())
    # Connected seven-normal singlets without paying for an orientation gain twice.
    parity=load('A0020-parity');lab=load('A0020-label-parity')
    it={(tuple(mu),tuple(nu)):v for mu,nu,c,d0,v,s in parity['trace_bounds']}
    label={(n,tuple(mu)):(L,abs(z)) for n,mu,L,z,I,t,old,new in lab['rows']}
    rows=[];expensive={};sites={}
    for n in range(4,10):
        h=0;largest=0
        for nn,j,m,mu,nu,old,L,alternate,c,t,I in data:
            if n!=nn or j:continue
            mu=tuple(mu);count=I*L
            if 2*m==12 and mu==tuple(8-v for v in reversed(mu)):
                l,v=label[n,mu];assert l==L;tr=it[mu,()]
                count=min(L*((I+tr)//2),(L*I+v*tr)//2)
            h+=min(count,L*spin[mu]);largest=max(largest,L)
            rows.append([n,m,list(mu),L,I,spin[mu],count,min(count,L*spin[mu])])
        jets=closed['closed_nine']['by_jet'][str(n)]
        assert sum(r[-2] for r in rows if r[0]==n)==jets[0]
        cap=closed['absolute_closed_caps'][str(n)]
        expensive[n]=dict(rank_four_singlet_cap=h,positive_jets=sum(jets[1:]),rank_above_four_cap=min(cap,h+sum(jets[1:])),
            original=cap,rank_four_momentum_sites_for_first_symbols=largest)
        sites[n]=largest
    full=1+sum(q['rank_above_four_cap'] for q in expensive.values())
    return dict(Spin7_singlets=[[list(k),v] for k,v in spin.items()],torus_degree_bound=grid_degree,representation_dimension_bound=bd,
        grid=N,primes=ps,second_grid=[N2,p2],normal_exterior_controls={str(k):v for k,v in known.items()},rows=rows,
        by_arity=expensive,upper_on_rows_with_rank_above_four=full,total=closed['lower'],
        guaranteed_difference=closed['lower']-full,seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(calculate(),indent=2))

