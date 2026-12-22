"""Reproducible engineering interval. Only integer times and rational arithmetic.
This extrapolates an explicit shared interpolation schedule, not a complexity bound.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from math import comb
from A0006_benchmark import controls
def read(s):return json.loads(Path(__file__).with_name('A0006-'+s+'.json').read_bytes())
def main():
    controls();p=read('primitive-cost');r=read('route-trials');st=read('dual-stencil')
    g=1260;q=read('benchmark')['cpu_count'];day=86400*10**9
    nodes=comb(8+3,3);grams=comb(4+1,2);lines=4+6*6
    t=p['cpu_ns'];wall=p['wall_ns']
    def d(ns,graphs,n,workers=1,factor=F(1)):return F(ns*graphs*n,workers*day)*factor
    optimistic=d(t,g,nodes,q,F(1,4));nominal=d(t,g,nodes,q)
    high=d(wall,g,grams*(nodes+lines),1,F(4))
    break_even=F(7*q*day,g*t)
    Z=sum(st['final_support_by_ghost'])
    bounds={k:[str(k*optimistic),str(k*high)] for k in (1,8,32)}
    print(json.dumps(dict(shapes=g,cpu_count=q,scalar_simplex_nodes=nodes,pair_masses=grams,
        upper_line_nodes=lines,price_cpu_ns=t,price_loaded_wall_ns=wall,routing_cpu_ns=[i['cpu_ns'] for i in r],
        hard_source_observations_before_sharing=6*(5*8+44),
        raw_stencil_nonzero=Z,raw_stencil_scalar_monomials=st['distinct_scalar_monomials'],
        day_estimates={'optimistic_one_family':str(optimistic),'ideal_12_one_family':str(nominal),
                       'upper_one_family':str(high),'optimistic_44_ideal_at_nominal_cost':str(d(t,g,44,q)),
                       'single_geometry_12':str(d(t,g,1,q)),'break_even_geometry_count':str(break_even)},
        conditional_full_pass_intervals_days=bounds,
        qualifiers='Ideal linear CPU scaling for optimistic and nominal. Fourfold speedup/slowdown sensitivity. Scalar geometry shared across polarisations. High case prices 10 Gram channels independently in both bidegrees. Full source duration also includes unmeasured tensor contraction, physical transfer and matching.'),indent=2))
if __name__=='__main__':main()

