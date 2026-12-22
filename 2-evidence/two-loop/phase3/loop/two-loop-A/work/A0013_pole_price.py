"""Compare the ordinary direct evaluator and B9.3 pole-coefficient tomography.
The shared A12 adjoint is charged in both routes. Formal strength dimensions
are safe small-arity ceilings; the actual explicit-strength image is used
from five fields onwards. Per-family rates are extrapolations.
"""
import json
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
from math import prod
from A0012_ordinary_species import inverse,unpack
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def load(f):return json.loads((ROOT/(f+'.json')).read_bytes())

def main():
    controls();ambient,plane,twist=[load('A0013-pole-dimensions_'+s)['rows'] for s in ('ambient','plane','twist')]
    a12=load('A0012-price');groups=load('A0012-grouped-price');direct=load('A0013-lower-price')
    census=load('A0012-ordinary-species')['census'];bare=unpack(inverse('HCS','P')[1][1])
    B=json.loads((ROOT.parents[1]/'two-loop-B/work/B9-flux-blocks.json').read_bytes())
    cap_by_n={int(k):v for k,v in B['max_rank'].items()}
    sums=Counter();num=[0,0,0];times=[0.,0.,0.];hist={};by={};dense_lower=0
    for x,y,z in zip(ambient,plane,twist):
        assert x[:3]==y[:3]==z[:3];h,c,s=x[:3];n=h+c+s;k=f'{h},{c},{s}';even=max(4,n+(n%2))
        form,physical=((y[j]+z[j])//2-x[j] for j in (3,4))
        assert all((y[j]+z[j])%2==0 for j in (3,4)) and 0<=physical<=form
        use=physical if n>=5 or not c else form
        lo=physical if n>=5 or not c else 0
        dense_lower+=lo
        p,f=a12['rates_by_even_bin'][str(even)];g=groups['grouped_rate'][str(even)]
        lines=[0,0,0]
        for e,P,F in census.get(k,[]):
            removed=bare.get((h,c,s,e),0) if e>3 else 0
            vals=(P-12*removed,6*F-6*removed,3*removed)
            for j,(v,t) in enumerate(zip(vals,(p,f,g))):
                num[j]+=v*use;times[j]+=v*use*t;lines[j]+=v
        hist[k]={'formal_rank':form,'dC_character':physical,'priced_rank':use,
            'lower_rank_used':lo,'per_read_word_counts':lines,'max_angular_rank':B['content_bounds'][k][0]}
        v=by.setdefault(n,[0,0,0,0]);v[0]+=form;v[1]+=lo;v[2]+=use;v[3]+=physical if not c else 0
        sums['formal']+=form;sums['priced']+=use
    ttop={}
    for k in ('0,10,0','1,9,0'):
        rank=B['content_bounds'][k][0];copies=B['top_nonzero_pairs'][k]
        assert rank in (57,84)
        ttop[k]={'universal_rank':rank,'admitted_pairs':copies,'square_entries_ceiling':copies*rank**2,'cubic_units_ceiling':copies*rank**3}
    cubes=sum(v['cubic_units_ceiling'] for v in ttop.values());T=sums['priced']
    # Lookup, construction and field multiplicities are separate from dense block solves.
    dense_intertwiners={k:rate*cubes for k,rate in [('one_prime_seconds',a12['fixed_prime_seconds_per_cubic_unit']),('rational_cubic_proxy_seconds',a12['exact_rational_seconds_per_cubic_unit'])]}
    # A crude cost for the general dense interpolation if no adapted basis
    # is supplied. Each separate field histogram uses its own square system.
    cubic=sum(h['priced_rank']**3 for h in hist.values());sq=sum(h['priced_rank']**2 for h in hist.values())
    r={'pole_dense_quantum_rows':[dense_lower,T],'raw_formal_pole_rows':sums['formal'],
       'price_by_n_formal_low_priced_formfree':by,'full_explicit_strength_lower_words':num,
       'word_seconds_by_channel':times,'word_seconds':sum(times),'ideal_1000_seconds':sum(times)/1000,
       'dense_values_min_eight_byte_bytes':8*dense_lower,
       'budget_per_complete_pole_read_1000cores_2days_seconds':float(Q(2*86400*1000,dense_lower)),
       'one_microsecond_per_complete_pole_read_ideal_1000_seconds':dense_lower/10**9,
       'unadapted_dense_interpolation_square_entries':sq,'unadapted_one_prime_interpolation_seconds':a12['fixed_prime_seconds_per_cubic_unit']*cubic,
       'top_geometry':ttop,'top_geometry_solve_proxy':dense_intertwiners,'lower_block_bounds':{k:v for k,v in cap_by_n.items() if k<=9},
       'common_residual_calibration_solve_seconds':direct['one_prime_dense_cubic_seconds'],
       'ordinary_direct_lower_seconds':direct['quantum_worker_seconds'],'ordinary_direct_placements':direct['ordinary_placements'],
       'ordinary_action_count_to_dense_pole_rows_ratio':direct['ordinary_placements']/T,
       'old_connected_plane_tomographic_rows':load('A0012-plane-action-dims')['total'],
       'old_no_pole_quantum_tomography_seconds':sum(groups['inventory']['tomography']['seconds']),
       'histogram':hist,'assumptions':'Multiple exact lower ordinary off-shell pole coordinates can enter one calibrated row. Dense interpolation is optional if a dual coefficient oracle is already supplied. Counts do not predict the sparsity of f s9 R; strict C-gauge rows are screened in both methods.'}
    print(json.dumps(r,indent=2))
if __name__=='__main__':main()
