"""Fast independent arithmetic checks for the scientific receipts and the stated scopes."""
import argparse
from fractions import Fraction as Q
from math import factorial,isclose

from B18_flags import publish
from B19_price import a,b


def calculations():
    signed=[]
    for v in b('B19-pauli-sunset')['tests']:
        z=Q()
        for i,j,k,l,mask,mass,hd,term in v['partitions']:
            legs=i,j,k,l
            parity=sum(y>x for n,y in enumerate(legs) for x in legs[n+1:])%2
            val=(-1)**(1+parity)*mass**9*Q(hd);assert val==Q(term);z+=val
        assert len(v['partitions'])==v['nonzero']==96
        assert Q(v['period_factor'])==Q(-1,23956349788800)
        assert z*Q(v['period_factor'])==Q(v['stripped_normal_residue'])
        signed.append(v['stripped_normal_residue'])
    for name in ('lower-ghost','ghost-uv'):
        v=b('B19-'+name)
        if name=='lower-ghost':
            by=v['raw_partial_sums_by_first_arc_length'];norm=v['normalization'];ans=v['integrand']
            assert sum(v['nonzero_subsets_by_first_arc_length'])==424
            assert v['original_oriented_words']==10*factorial(9)
        else:
            by=v['raw_by_first_arc_length'];norm=v['common_flux_and_exchange_normalization'];ans=v['routed_UV_coefficient']
            assert v['simultaneous_loop_homogeneity']==-22 and v['total_external_degree']==20
        assert sum(map(Q,by))*Q(norm)==Q(ans)!=0
    old=a('A0021-complete-price')['models']['angular,supplied_duals']['seconds']
    F=b('B19-charged-price');graph=F['models']['angular,supplied']
    for q in [F['direct'],*F['models'].values()]:
        assert isclose(sum(x['whole_per_row']*x['rows'] for x in q['rank_details']),q['lower'],rel_tol=1e-14)
        assert isclose(sum(q['shared_period_setup'])+q['lower']+q['upper']+q['tomography'],q['seconds'],rel_tol=1e-14)
    S=b('B19-sites');assert F['rank_budgets']==[2825099,328615,274796,4483]
    assert sum(F['rank_budgets'])==3432993 and S['total_projected_tails']['7']==0
    charge=b('B19-upper-charges')['all'];vals=charge['elementary_divisor_valuations']
    assert vals==[0]*6+[2]*2
    check=b('B19-compact-price');lengths=[9-j for j in vals]
    assert sum(e*(e+1)//2 for e in lengths)==check['coupled_upper_scalar_jet_multiplications']==326
    for row in [check['coupled_upper_single_metric'],*check['one_reading'].values()]:
        assert row['charged_updates']==sum(row['stages'].values())
    for name,d in check['models'].items():
        assert d['total_updates']==d['lower_updates']+d['upper_updates']
        assert d['total_updates']<b('B19-background-price')['lower_models'][name]['total_updates']
    z=b('B19-upper-zero')
    assert z['ordered_chains_before_screen']==11*factorial(10)
    assert z['ordered_chains_after_forcing_four_pairs']==6*factorial(8)
    assert z['ordered_chains_contributing_after_weak_flux']==0
    assert F['upper_raw_evaluations']==sum(b('B19-upper-axes')['counts_by_outer'])==176202180
    for chart,stem,rows in [('form','090',2),('mixed','324-270',20)]:
        z=b('B19-hard-flow-'+chart+'-'+stem)['rows'];assert len(z)==rows
        assert all(all(x<=y for x,y in zip(t['orbits'],t['normal_flux_screen'])) for t in z)
    assert graph['seconds']<b('B19-final-price')['models']['angular,supplied']['seconds']<old
    cell=max(graph['rank_details'],key=lambda x:x['cell'])
    return dict(fully_integrated_Pauli_family_residues=signed,
                independently_recombined_Pauli_partitions=288,
                selected_graph_worker_seconds=graph['seconds'],direct_graph_worker_seconds=F['direct']['seconds'],
                prior_A21_worker_seconds=old,forecast_fractional_saving=1-graph['seconds']/old,
                dominant_cell=cell,raw_upper=F['upper_raw_evaluations'],upper_taylor_ring_lengths=lengths,
                independent_single_metric_original_nine_updates=check['one_reading']['9,4,2']['charged_updates'])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=calculations();publish('B19-audit.json',z,v.verify);print(z['selected_graph_worker_seconds'],z['dominant_cell']['cell'])
