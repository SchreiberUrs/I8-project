"""Independent radial/angular bounds, rational sphere designs and calibration throughput checks."""
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb,prod
from pathlib import Path
import json
from B10_simplex_sphere import W
from B10_normal_trace import fmpq_mat,fmpq
def weights(x,m):
    M=fmpq_mat([[fmpq(str(v**i)) for v in x] for i in range(len(x))])
    return [Q(str(v)) for v in M.solve(fmpq_mat([[fmpq(str(v))] for v in m])).entries()]
def rational_axes(h):
    pairs=[]
    for i in range(h+1):
        t=Q(i+1,h+2)
        pairs.append(((1-t*t)/(1+t*t),2*t/(1+t*t)))
    vals=[x*x for x,_ in pairs]
    w=weights(vals,[Q(1,2*j+1) for j in range(h+1)])
    v=weights(vals,[Q(comb(2*j,j),4**j) for j in range(h+1)])
    # Independent product cubature on all real monomials, separating the four
    # azimuth signs analytically. Total degree is even because only axis dyadics occur.
    ztab={(a,b):sum(u*c**a*s**b for u,(c,s) in zip(w,pairs))
          for a in range(0,2*h+1,2) for b in range(0,2*h-a+1,2)}
    atab={(a,b):sum(u*c**a*s**b for u,(c,s) in zip(v,pairs))
          for a in range(0,2*h+1,2) for b in range(0,2*h-a+1,2)}
    checked=0
    for n in range(2*h+1):
        if n%2:continue
        for a in range(n+1):
            for b in range(n-a+1):
                c=n-a-b
                lhs=Q() if a%2 or b%2 else ztab[c,a+b]*atab[a,b]
                rhs=Q() if any(k%2 for k in (a,b,c)) else Q(prod(prod(range(i-1,0,-2)) for i in (a,b,c)),prod(3+2*j for j in range(n//2)))
                assert lhs==rhs
                checked+=1
    return checked
def windows(m):
    # For s insertions maximize propagator and local-vertex numerator degrees.
    # g is the total radial degree after adding three shifted path symbols,
    # h the smooth Taylor degree, and p the derivative degree of both endpoints.
    K=23+m;Dpath=24+4*m;Dsew=30+4*m
    for r in range(m+1):
        for s in range(r+1):
            lead=2*(s+1)-(s+1+2*s)
            for exp in range(lead,K-r+2):
                add=exp-lead;ang=s+1+2*s+add
                assert exp+r-1>=0 and ang<=Dpath
    for p in range(5):
        for s in range(m+1):
            for h in range(K+1):
                g=22+p-h
                assert 4*s+g+h+p<=Dsew
                assert g+h+m-3<=K
    return dict(radial=K,max_raw_path=Dpath,max_sewn=Dsew)
def main():
    curr=W/'B10-heat-price.json';x=json.loads(curr.read_bytes());rates=json.loads((W/'B10-heat-rates.json').read_bytes())
    z={m:windows(int(m)) for m in x['dense_reference']};axis={str(h):rational_axes(h) for h in range(2,14)}
    orig={int(k):v for k,v in x['original_direct_heat_placements'].items()};total=0;explicit=0;twoinc=0
    # The older two-normal rational metric construction also works on unprojected
    # testers. Use two azimuth signs with positive rational half-circle samples;
    # a common shift of the two equal eigenvalues is already independent of angle.
    for m,count in orig.items():
        h=m+2;s=x['separable_reference'][str(m)]['full_single_metric_units']
        total+=count*(1+6*h)*s;explicit+=count*(1+24*h*(h+1)**2)*s
        nodes=sum(h-2*j+1 for j in range(h//2+1))
        central=1+h//2
        twoinc+=count*(central+(nodes-central)*2*(h+1))*s
    a=x['separable_arithmetic_envelopes']
    assert total==a['rational_invariant_tester_units'] and explicit==a['rational_explicit_axis_units']
    costs={g:format(twoinc*D(str(rates[g][-1]['seconds_per_cubic_unit'])),'.8E') for g in ('prime','rational')}
    neutral=sum(D(v['full_231_node_evaluations_proxy_seconds']) for k,v in x['neutral_ray_only_estimate'].items() if k!='FP')
    assert neutral==D('30720849.39')
    dst=W/'B10-price-recheck.json';src=(Path(__file__),curr,W/'B10-metric-samples.json',W/'B10-heat-rates.json',W/'B10-simplex-sphere.json')
    dst.write_text(json.dumps(dict(padded_windows=z,rational_orientation_checks=axis,
       compact_two_normal_explicit_rational_metric_units=twoinc,compact_two_normal_explicit_evaluation_proxy_seconds=costs,
       neutral_tensor_node_evaluations_231_seconds=str(neutral),
       original_materialized_lower_rows=x['live_lower_products'],maximum_cluster_budget=10**9,
       explicit_all_lower_rows_budget_seconds_per_row=str(D(10**9)/x['live_lower_products']),
       explicit_all_lower_placements_budget_seconds_per_placement=str(D(10**9)/x['lower_placements']),
       inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('rational monomials',sum(axis.values()),'two-normal',costs,'neutral',neutral,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

