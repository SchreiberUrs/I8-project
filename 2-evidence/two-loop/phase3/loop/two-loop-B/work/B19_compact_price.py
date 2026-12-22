"""Price a sparse endpoint jet sew and projective sphere quadrature of the whole stationary product."""
import argparse
from decimal import Decimal as D
from functools import cache
from math import comb

from B18_flags import publish
from B19_background_price import b,price,fixed20,N
from B19_jet_sew import layouts


@cache
def one(m,f,t,h,projective=False):
    zz=price(m,f,t,h);F=30+4*m;K=23+m;r=zz['formal_radial_bound']
    before=zz['stages'];J=comb(33+2,2);j=comb(11+2,2)
    triple=N**3;pair=N*N
    # Each endpoint jet has total derivative order <=2. Each propagator has an
    # arbitrary symmetric 0/1/2 derivative at each end.
    arrays=2*J*triple+3*j*j*pair
    nodes=zz['angular_sites'];ext=1;terminal=before['terminal_path_arrays'];moment=before['exact_sphere_weights']
    if projective:
        assert not t
        d=10;nodes=comb(F+d,d);ext=6
        # Aggregate the groups of homogeneous degree at w_(11)=1. Homogenize
        # the even/odd groups separately by Horner in the diagonal quadratic norm;
        # then do two separable evaluations on the ten-variable affine simplex.
        terminal=(2**m*(K+1)*pair*16*comb(15,4)*
                  (zz['old_angular_sites']+(F+1)*(2*(d+2)+4*d+8)*nodes))
        moment=4*d*(F+1)*nodes
    signs=2**(m-f);cf=2**(f//2);nt=2*m+1;nr=5*r+1
    # First evaluate along one grid axis and retain those polynomials for the second.
    rect=2*min(nt*(r+1)*(m+1+nr),nr*(m+1)*(r+1+nt))
    pack=nodes*arrays*signs*(2**m)*(r+1)*cf
    evaluation=nodes*arrays*signs*rect*cf**2
    sew_unit=sum(layouts(11))*(N**4+N**3)+J*N**3
    sew=nodes*signs*nt*nr*cf**3*sew_unit
    stages=dict(charged_inverse_and_Riesz=before['charged_inverse_and_Riesz'],
                terminal_path_arrays=terminal,sign_packing=ext*pack,
                packed_polynomial_evaluations=ext*evaluation,five_factor_tensor_sews=ext*sew,
                exact_sphere_weights=moment)
    return dict(m=m,f=f,t=t,h=h,angular_sites=nodes,projective_quadratic_extension=projective,
                even_signs=signs,ordinary_label_values=nt,ordinary_radial_values=nr,
                sparse_left_right_jet_schedules=layouts(11),finite_array_entries=arrays,
                common_updates=zz['common_symbol_updates'],charged_updates=sum(stages.values()),stages=stages)


def choose(m,f,t,h):
    choices=[one(m,f,t,h)]
    if not t:choices.append(one(m,f,t,h,True))
    return min(choices,key=lambda v:v['charged_updates'])


def compute():
    earlier=b('B19-background-price');rates={k:D(v) for k,v in earlier['scalar_rate_seconds'].items()}
    sites=b('B19-sites')['sites'];bud=earlier['rank_product_budgets'];lens=earlier['upper_charged_lengths']
    jet=sum(v*(v+1)//2 for v in lens);table={}
    for t in (0,1,2):
        for m in range(5,10):
            for f in range(0,m-3,2):
                table[f'{m},{f},{t}']=choose(m,f,t,4)
    up=choose(10,0,0,8);models={}
    for name,axes in [('preprojected',False),('explicit_rational_axes',True)]:
        shared=sum(v['zero_grade_sites']*fixed20(int(k),axes)*table[f'{k},0,2']['common_updates'] for k,v in sites.items())
        mx=[max((v['charged_updates']*fixed20(v['m'],axes),k) for k,v in table.items() if v['t']==t) for t in (2,1,1,0)]
        lower=sum(cap*max(v[0] for v in mx[:j+1]) for j,cap in enumerate(bud))+shared
        upper=231*fixed20(10,axes)*(up['common_updates']+jet*up['charged_updates'])
        models[name]=dict(lower_updates=lower,upper_updates=upper,shared_lower_updates=shared,
            maximum_lower_units_and_histogram=mx,total_updates=lower+upper,
            price={k:format(D(lower+upper)*v,'.9E') for k,v in rates.items()},
            lower={k:format(D(lower)*v,'.9E') for k,v in rates.items()},
            upper={k:format(D(upper)*v,'.9E') for k,v in rates.items()})
    for name,z in models.items():assert z['total_updates']<earlier['lower_models'][name]['total_updates']
    return dict(one_reading=table,coupled_upper_single_metric=up,coupled_upper_scalar_jet_multiplications=jet,
                rank_budgets=bud,models=models,rates=earlier['scalar_rate_seconds'],
                target_nine_per_metric={k:format(r*table['9,4,2']['charged_updates'],'.9E') for k,r in rates.items()},
                terminal_nine_footprint_from_prior=earlier['one_reading_by_arity_fermions_tangent_tori']['9,4,2']['one_prime_older_single_subset_bytes'])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    ans=compute();publish('B19-compact-price.json',ans,v.verify)
    print([x['price'] for x in ans['models'].values()],ans['target_nine_per_metric'])
