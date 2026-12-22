"""Explicit dense covariant inverse-symbol schedule, and separately priced neutral-ray ingredients and calibration."""
from decimal import Decimal as D
from math import comb
from pathlib import Path
from hashlib import sha256
import json
from B10_normal_trace import W
A=W.parents[1]/'two-loop-A/work'
def read(path):return json.loads(path.read_bytes())
def coeff(t):return comb(t+11,11)
def raw(m):
    # Full interacting physical 583 and two copies of the directed vector/spinor ghost fibre 43.
    n=669;K=23+m;ang=24+4*m;end=30+4*m;M=coeff(ang);E=coeff(end)
    h=m+2;nodes=(h+1)//2
    # Exact scalar cubature on the common transverse axis: h+1 polar nodes, 2h+1 azimuths.
    axes=(h+1)*(2*h+1)
    rational_axes=4*(h+1)**2
    derivative_layout=(1+33+33**2)**2
    # Upper counts in field multiplies/adds. A dense Fourier map for each Laurent/field entry
    # and a coefficient convolution for each coordinate-space multiplication are costed.
    steps=(3**m-2**m)*4*coeff(3)*(K+1)*M*n**3
    den=2**m*(K+1)*14*M*n**2
    fourier=2**m*(K+1)*M*M*n*n
    sew=5**m*comb(K+3,3)*derivative_layout*(3*n**4+3*n**3)*E**2
    total=steps+den+fourier+sew
    return dict(labels=m,radial_orders=K+1,path_degree=ang,sewn_degree=end,path_monomials=M,sewn_monomials=E,
         full_array_cells=2**m*(K+1)*M*n**2,single_subset_bytes_one_prime=8*(K+1)*M*n*n,
         all_subset_bytes_one_prime=8*2**m*(K+1)*M*n*n,metric_nodes=nodes,raw_axis_samples=axes,rational_axis_samples=rational_axes,rational_metric_nodes=h,
         single_scalar_matrix_updates=steps,scalar_denominator_updates=den,angular_Fourier_updates=fourier,
         sewn_scalar_updates=sew,single_metric_units=total,
         cost_with_invariant_tester=(1+6*nodes)*total,
         cost_with_explicit_axis_cubature=(1+6*nodes*axes)*total,
         rational_invariant_tester_units=(1+6*h)*total,
         rational_explicit_axis_units=(1+6*h*rational_axes)*total)
def separated(m,T):
    # Compute each endpoint product by pointwise multiplication on the total-degree
    # simplex. Fourier trace powers and forward/inverse evaluation are separable.
    n=669;d=11;K=T['radial_orders']-1;A=T['path_degree'];F=T['sewn_degree']
    M=T['path_monomials'];E=T['sewn_monomials'];M4=coeff(A+4)
    assignments=3**m-2**m
    # Each nonempty V_J, shifted along an incoming subset, has at most four
    # powers of z after its free numerator is included. Count its construction by
    # dense polynomials of degree <=3, separately from each n-by-n multiplication.
    rec=assignments*4*(K+1)*M*(n**3+coeff(3)*n**2)
    scalar=2**m*(K+1)*14*M*n**2
    inversion=2**m*(K+1)*n**2*2*d*(A+1)*M
    derivatives=comb(d+4,4)
    # Each derivative allocation includes at most 16 subsets of four endpoint
    # momenta (k+p). Distinct symmetric derivative multiindices commute here.
    transform=2**m*(K+1)*n**2*16*derivatives*(2*d*(A+5)*M4+2*d*(F+1)*E)
    layout=(1+3*d+(3*d)**2)**2
    sew=5**m*comb(K+3,3)*layout*(3*n**4+3*n**3)*E
    # The linear weights for the angular average come from the transpose of the
    # two one-coordinate inverse maps on the same simplex.
    orient=2*d*(F+1)*E
    total=rec+scalar+inversion+transform+sew+orient
    h=m+2;axis=4*(h+1)**2
    return dict(angular_inverse_updates=rec,scalar_propagator_updates=scalar,coefficient_recovery=inversion,
        Fourier_trace_and_simplex_updates=transform,endpoint_updates=sew,moment_weight_updates=orient,
        full_single_metric_units=total,rational_invariant_tester_units=(1+6*h)*total,
        rational_explicit_axis_units=(1+6*h*axis)*total,derivative_multiindices_per_path=derivatives)

def main():
    direct=read(A/'A0013-lower-price.json');up=read(A/'A0012-direct-probe-counts.json')
    rates=read(W/'B10-heat-rates.json');rank=read(A/'A0012-price.json')['ambient_rank']
    # Six ordinary scalar equivalents for a plain dual calculation at a node: 3 products in
    # a primal/first-derivative product, up to a factor 2 for its additions and accumulation.
    tab={m:raw(m) for m in range(2,11)}
    counts={int(k):int(v) for k,v in direct['ordinary_placements_by_arity'].items()}
    for k,v in up['upper_subleading_queries'].items():
        m=sum(map(int,k.split(',')));counts[m]=counts.get(m,0)+v
    counts[10]=counts.get(10,0)+2*1848    # at most both top physical ordinary contents per signed product
    classical=read(A/'A0012-price.json')
    sums={key:sum(n*tab[m][key] for m,n in counts.items()) for key in
             ('cost_with_invariant_tester','cost_with_explicit_axis_cubature','rational_invariant_tester_units','rational_explicit_axis_units')}
    extrap={k:{g:format(D(z)*D(str(rates[g][-1]['seconds_per_cubic_unit'])),'.8E')
      for g in ('prime','rational')} for k,z in sums.items()}
    simple={m:separated(m,row) for m,row in tab.items()}
    scount={key:sum(n*simple[m][key] for m,n in counts.items()) for key in
        ('rational_invariant_tester_units','rational_explicit_axis_units')}
    sextrap={k:{g:format(D(z)*D(str(rates[g][-1]['seconds_per_cubic_unit'])),'.8E')
        for g in ('prime','rational')} for k,z in scount.items()}
    shape=read(W/'B10-canonical-physical.json')['canonical_shapes_through_radial_20']
    ray={}
    for spec,dt in [('RS','19.50'),('boson','8.81')]:
        r=max(max(v) for v in shape[spec]);one=D(dt)*r
        ray[spec]=dict(maximum_sites=r,measured_seconds_all_open_jets=dt,one_fixture_node_evaluations_proxy_seconds=str(one),
           full_231_node_evaluations_proxy_seconds=str(231*one))
    ray['FP']=dict(complete_source_tensor_entries=read(W/'B10-canonical-fp.json')['stored_integer_entries'],
           complete_source_table_measured_seconds='0.49')
    dst=W/'B10-heat-price.json'
    sources=(Path(__file__),W/'B10-heat-rates.json',W/'B10-ray-parametrix.json',W/'B10-ray-recheck.json',
       W/'B10-nested-quadrature.json',W/'B10-canonical-physical.json',W/'B10-canonical-inverse.json',W/'B10-canonical-jets.json',
       W/'B10-canonical-fp.json',W/'B10-simplex-sphere.json',A/'A0012-price.json',A/'A0012-direct-probe-counts.json',A/'A0013-lower-price.json',A/'A0012_ordinary_species.py')
    result=dict(dense_reference=tab,original_direct_heat_placements=counts,live_lower_products=direct['lower_rows'],
       lower_placements=sum(direct['ordinary_placements_by_arity'].values()),upper_subleading_placements=up['upper_subleading_queries_count'],
       dense_arithmetic_envelopes=sums,extrapolated_worker_seconds=extrap,minimum_original_dense_rank=rank[0],
       full_original_dense_square_bytes=8*rank[0]**2,original_first_prime_reference_seconds=classical['tables']['direct,one_prime']['total_worker_seconds'],
       separable_reference=simple,separable_arithmetic_envelopes=scount,separable_extrapolated_worker_seconds=sextrap,
       neutral_canonical_shapes=shape,neutral_ray_only_estimate=ray,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in sources})
    dst.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(counts,sextrap,ray,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
