"""Exact dimensions and dense scalar-operation envelopes for a full charged background contraction."""
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import product
from math import comb
import argparse
import json
from B18_flags import WORK,publish
from B19_fibre_sew import weight_nodes

def b(n):return json.loads((WORK/(n+'.json')).read_bytes())
N=669
def cout(x):return comb(x+11,11)
def price(m,f,t,h):
    """m labels; f odd labels; t commuting tangent boosts; h common labelled pure background waves."""
    ref=b('B10-heat-price')['dense_reference'][str(m)]
    A=ref['path_degree'];F=ref['sewn_degree'];K=ref['radial_orders']-1
    M=ref['path_monomials'];E=ref['sewn_monomials'];E1=weight_nodes(F,t)
    der=comb(15,4);n2=N*N;n3=n2*N;n4=n3*N
    # Group a first-order derivative once or an arbitrary two-derivative allocation at each end.
    layout=(1+33+33**2)**2
    per_packed=4*(K+1)*M*(n3+comb(14,11)*n2)
    per_den=(K+1)*14*M*n2
    per_inv=(K+1)*n2*22*(A+1)*M
    # All Cartesian paths remain available; no quotient of a Fourier symbol prior to its transform.
    path_fourier=(K+1)*n2*16*der*22*(A+5)*cout(A+4)
    # Site evaluation uses slices at fixed power of the eliminated Witt product.
    # Sorting monomials is linear in the full simplex; repeat axis transforms for each slice.
    if t:
        d=10-t;Nreduced=comb(F+d,d)
        terminal_eval=(K+1)*n2*16*der*(E+(F+1)*(2*d*(F+1)*Nreduced+E1))
    else:terminal_eval=(K+1)*n2*16*der*22*(F+1)*E
    b0=m-f;signs=2**max(0,b0-1);cf=2**(f//2)
    radial_bound=2*m+30;times=5*m+1;rads=5*radial_bound+1
    # Five endpoint/path arrays, each bounded by the size of a cubic tensor.
    pack=E1*layout*5*n3*signs*2**m*(radial_bound+1)*cf
    # Rectangular Horner evaluations. Independent sums per coefficient use at most two scalar updates.
    evaluate=E1*layout*5*n3*signs*times*rads*(m+1)*(radial_bound+1)*2*cf**2
    contract=E1*layout*signs*times*rads*cf**3*(3*n4+3*n3)
    moment=22*(F+1)*E
    common=(3**h-2**h)*per_packed+2**h*(per_den+per_inv+path_fourier)
    dynamic=(3**m-2**m-(3**h-2**h))*per_packed+(2**m-2**h)*(per_den+per_inv+path_fourier)
    stages=dict(charged_inverse_and_Riesz=dynamic,terminal_path_arrays=2**m*terminal_eval,
                sign_packing=pack,packed_polynomial_evaluations=evaluate,
                five_factor_tensor_sews=contract,exact_sphere_weights=moment)
    alternative=b('B10-heat-price')['separable_reference'][str(m)]['full_single_metric_units']
    return dict(labels=m,fermions=f,common_waves=h,tangent_tori=t,angular_sites=E1,old_angular_sites=E,
                sign_nodes=signs,Clifford_dimension=cf,formal_radial_bound=radial_bound,
                label_degree_samples=times,radial_samples=rads,common_symbol_updates=common,
                per_complete_product_single_metric_updates=sum(stages.values()),stages=stages,
                old_single_metric_padded_updates=alternative,one_prime_older_single_subset_bytes=ref['single_subset_bytes_one_prime'])
def fixed20(m,raw_axes):
    degree=m+2
    return 1+6*degree*(4*(degree+1)**2 if raw_axes else 1)
def compute():
    old=b('B10-heat-rates');rates={k:D(str(old[k][-1]['seconds_per_cubic_unit'])) for k in ('prime','rational')}
    sites=b('B19-sites')['sites'];nsites={int(k):v['zero_grade_sites'] for k,v in sites.items()}
    lo={};table={}
    for t in (0,1,2):
        for m in range(5,10):
            for f in range(0,m-3,2):
                v=price(m,f,t,4);table[f'{m},{f},{t}']=v
    # Work at every hard centre even when no selected row uses it. Inverse and Riesz coefficients
    # are reusable at all regular recoils with the same hard waves and at every soft polarization.
    model=b('B19-principal-torus-price-metric-mixed-form')['rank_budgets']
    coeffs=b('B19-upper-charges')['all']['required_scalar_jet_lengths']
    upper=price(10,0,0,8)
    for lab,axes in [('preprojected',False),('explicit_rational_axes',True)]:
        shared=sum(nsites[m]*fixed20(m,axes)*table[f'{m},0,2']['common_symbol_updates'] for m in nsites)
        maxes=[]
        for t in (2,1,1,0):
            vals=[(v['per_complete_product_single_metric_updates']*fixed20(v['labels'],axes),k)
                  for k,v in table.items() if v['tangent_tori']==t]
            maxes.append(max(vals))
        # site rank budgets are nested; charge the maximum allowed tariff at or below each rank.
        lower=sum(n*max(v[0] for v in maxes[:i+1]) for i,n in enumerate(model))
        # A single coupled weak probe can carry both H and C. Six charged elementary divisors
        # need length 9 and two length 7. Triangular jet multiplication charges every scalar update.
        # Build the pure neutral polynomials independently of the two charges and their orientations.
        full=upper['per_complete_product_single_metric_updates'];oldfull=upper['old_single_metric_padded_updates']
        upper_seed=231*fixed20(10,axes)*upper['common_symbol_updates']
        up=231*fixed20(10,axes)*sum(n*(n+1)//2 for n in coeffs)*full
        # An alternative, fully separated-scalar B10 schedule is always legal at the same complete
        # perturbiner (use the same radial/polynomial truncations). Give its price separately.
        ol=max(v['old_single_metric_padded_updates']*fixed20(v['labels'],axes) for v in table.values())*sum(model)
        ou=231*fixed20(10,axes)*sum(n*(n+1)//2 for n in coeffs)*oldfull
        tot=lower+shared+up+upper_seed
        lo[lab]=dict(lower_updates=lower,common_lower_updates=shared,upper_updates=up,
                     common_upper_updates=upper_seed,total_updates=tot,lower_max_units_by_rank=maxes,
                     independent_B10_perturbiner_updates=ol+ou,
                     worker_second_proxy={k:format(D(tot)*r,'.9E') for k,r in rates.items()},
                     lower_worker_second_proxy={k:format(D(lower+shared)*r,'.9E') for k,r in rates.items()},
                     upper_worker_second_proxy={k:format(D(up+upper_seed)*r,'.9E') for k,r in rates.items()})
    return dict(lower_models=lo,one_reading_by_arity_fermions_tangent_tori=table,upper_one_metric=upper,
                upper_charged_lengths=coeffs,upper_neutral_fixtures=231,rank_product_budgets=model,
                scalar_rate_seconds={k:str(r) for k,r in rates.items()},
                scope='Contraction of the complete supplied gauge-fixed local cubic and Hessian symbols on the stationary perturbiner, including all charged virtual sectors, derivative placements, propagators, signs, normal sources and periods. Fixed S3 matching, construction of a classical calibration basis, and compilation of classical local vertices are separate.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    out=compute();publish('B19-background-price.json',out,v.verify)
    print([(k,x['worker_second_proxy'],x['upper_worker_second_proxy']) for k,x in out['lower_models'].items()])
