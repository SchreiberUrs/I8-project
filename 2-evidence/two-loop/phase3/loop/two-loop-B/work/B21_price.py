"""Compare only matched rank-six tariff entries with the complete measured subrows."""
import argparse
from fractions import Fraction as F
from B21_common import WORK,TRACK,AW,controls,record,sha256,json
from A0022_price import price_phase

def load(path):return json.loads(path.read_bytes())
def local(stem):return load(WORK/('B21-'+stem+'.json'))

def main(verify,core=False):
    controls();D=load(AW/'A0022-number-select.json')['results']['direct']
    cell=max(D['allocations'],key=lambda v:v['cell']);case=cell['maximum']['by_arity']['9'][3]
    assert cell['rows']==201435 and cell['rank']==6 and case[1]=='5,2,2' and case[2]==[-4,0,0,0,4,-2,-2,-1,1]
    cp,sep,nb,nc=case[3:7];rate=price_phase()[3]['10'];gr=load(AW/'A0012-grouped-price.json')['grouped_rate']['10']
    rates=[rate['physical'],rate['FP'],gr];assert abs(cp-sum(x*y for x,y in zip(rates,nc)))<1e-4
    sub=local('complete-subrow-benchmark');tm=local('time-complete-subrow-benchmark');base=local('time-grouped-benchmark')
    from B21_extension import receipt
    measured=list(sub['complete_physical_FP_grouped_orbits']);active=list(sub['nonzero_physical_FP_grouped'])
    sums={k:F(v) for k,v in sub['signed_subrows_over_pi'].items()}
    fee=tm['wall_seconds'];extras={};remaining_three=sub['remaining_three_mark_grouped_orbits']
    if not core:
        for stage in ('odd','central'):
            if not receipt(stage).is_file():continue
            ext=local('extension-'+stage);cost=local('time-extension-'+stage)
            extra=cost['sum_successful_stage_seconds'] if cost['stages_resumed_from_identical_archived_outputs'] else cost['wall_seconds_this_session']
            extras[stage]=dict(seconds=extra,grouped=ext['grouped_orbits'],continuous=not cost['stages_resumed_from_identical_archived_outputs'])
            measured[2]+=ext['grouped_orbits'];remaining_three-=ext['grouped_orbits']
            active[2]+=ext['grouped_nonzero'];sums['all_measured_grouped']+=F(ext['signed_total_over_pi']);fee+=extra
        if 'central' in extras and 'odd' not in extras:
            from B21_extension import folders
            prerequisite=[p for p in sorted(folders('odd').glob('*.json')) if p.name[:2] in ('00','01','02','03')]
            assert len(prerequisite)==4;pre=sum(load(p)['seconds'] for p in prerequisite);fee+=pre
            extras['shared_metric_spinor_prerequisite_seconds']=pre
    oldpart=sum(x*y for x,y in zip(rates,measured))
    updated=cp-oldpart+fee;assert updated>sep
    counts=[x-y for x,y in zip(nc,measured)]
    res=dict(A22_direct_project_worker_seconds=D['seconds'],chosen_rank_six_cell_rows=cell['rows'],chosen_original_cell_worker_seconds=cell['cell'],
        original_separate_row_seconds=sep,original_compiled_row_seconds=cp,archived_physical_FP_grouped_rates=rates,
        original_bare_event_inventories=nb,compiled_event_inventories=nc,matched_measured_event_inventories=measured,
        remaining_compiled_event_inventories=counts,nonzero_integrals_in_each_class=active,matched_grade_three_remainder=remaining_three,
        continuous_core_wall_seconds=tm['wall_seconds'],incremental_complete_extension_seconds=extras,
        signed_subrows_over_pi={k:str(v) for k,v in sums.items()},measured_subrow_fraction_by_event_class=[str(F(a,b)) for a,b in zip(measured,nc)],
        old_tariff_on_same_compiled_subrow_seconds=oldpart,measured_from_wave_generator_seconds=fee,
        measured_full_subrow_speedup=oldpart/fee,measured_original_5727_grouped_orbit_family_seconds=base['wall_seconds'],
        cost_still_assigned_by_transfer_on_compiled_row=cp-oldpart,conditional_hybrid_compiled_row_seconds=updated,
        further_compiled_savings_needed_to_overtake_separate=updated-sep,
        fraction_of_remaining_archived_tariff_needed_to_overtake=(updated-sep)/(cp-oldpart),
        resulting_minimum_against_unrecalibrated_separate_option=min(updated,sep),
        conditional_selected_project_total_if_all_other_prices_held=D['seconds'],
        matched_scope='In the reported conditional scenario the remaining compiled words, the independent separate-symbol schedule, and the other allocations keep their archived tariffs. The measured disjoint subrow replaces only its own compiled price. A22 selected the separate-symbol option at this representative. Therefore the conditional selected figure stays fixed. It is not a corrected whole-row measurement. A representative tested at one set of external waves does not establish all other charge-profile maxima.',
        B19_history=dict(fully_direct_reported_rounded=6.09498e15,supplied_angular_reported_rounded=6.08724e15,
             original_upper_direct=load(WORK/'B19-delivery-price.json')['fully_direct']['upper'],
             scope='B19 used the earlier support/weight and stationary insertion schedules and did not publish an independently timed complete final A22 hard-H row. Its 6.09498 and 6.08724 quadrillion totals are taken at the precision of REPORT-B-0019.'))
    membership='spectator-crosscheck-core' if core else 'spectator-crosscheck'
    if (WORK/('B21-'+membership+'.json')).is_file():
        site_inventory=local('spectator-inventory')['physical_FP_grouped_totals']
        site_measured=local(membership)['screened_survivors_among_measured']
        site_remainder=[x-y for x,y in zip(site_inventory,site_measured)]
        site_price=sum(x*y for x,y in zip(rates,site_inventory))
        selection_overhead=sum(local('time-'+name)['wall_seconds'] for name in ('graded-inventory','spectator-inventory',membership))
        hybrid=fee+selection_overhead+sum(x*y for x,y in zip(rates,site_remainder))
        res['two_axis_specific_site']=dict(screened_compiled_inventory=site_inventory,retained_in_measured_families=site_measured,
            remaining_compiled_inventory=site_remainder,exact_additional_screened_zeros=[x-y for x,y in zip(nc,site_inventory)],
            uncalibrated_compiled_tariff_seconds=site_price,classification_and_validation_seconds=selection_overhead,matched_hybrid_compiled_seconds=hybrid,
            conditional_saving_from_original_compiled=cp-hybrid,conditional_minimum_against_original_separate=min(sep,hybrid),
            qualification='The second spectator torus fixes the actual external momenta and the regulator plane. Every excluded graph fails a necessary simultaneous weight test at this specific polarization site. All actually nonzero measured orbits are checked individually. Remaining survivor costs retain their archived rates, and the measured family costs include the executed one-axis build. The generic one-axis dictionary and 201435-row allocation have no such restriction without a new spanning proof.')
    if not core and (WORK/'B21-site-separate-check.json').is_file():
        check=local('site-separate-check');separate=local('site-separate-price')
        schedule=float(F(check['exact_total_from_archived_decimal_rates']))
        setup=tm['wall_seconds']+local('time-site-separate-price')['wall_seconds']+local('time-site-separate-check')['wall_seconds']
        corrected=schedule+setup
        site=res['two_axis_specific_site'];site.update(separate_stationary_placements=check['stationary_placements'],
            distinct_separate_root_signatures=check['square_free_generating_function_coefficients'],complete_separate_graph_tariff_seconds=schedule,
            conservative_separate_setup_and_screen_seconds=setup,conditional_separate_seconds_including_setup=corrected,
            conditional_site_minimum_seconds=min(corrected,site['matched_hybrid_compiled_seconds']),
            change_from_A22_selected_single_site_seconds=sep-min(corrected,site['matched_hybrid_compiled_seconds']),
            existing_A22_allocation_status='A22 has no certificate that every member of the rank-six allocation can use this particular simultaneous-weight polarization choice. This calculation updates the forecast of the explicit representative only.')
    if not core and (WORK/'B21-measured-site-crosscheck.json').is_file():
        supported=local('measured-site-inventory');census=local('measured-site-crosscheck');n=supported['physical_FP_grouped_totals']
        seen=census['screened_survivors_among_measured'];tail=[a-b for a,b in zip(n,seen)]
        null_outside=[0,0,0];null_time=0
        if (WORK/'B21-null-channels.json').is_file():
            null_outside=local('null-channels')['after_complete_local_operator_screen']['more_zero_words_outside_those_families']
            tail=[a-b for a,b in zip(tail,null_outside)];null_time=local('time-null-channels')['wall_seconds']
        assert min(tail)>=0
        overhead=null_time+sum(local('time-'+j)['wall_seconds'] for j in ('spectator-inventory','graded-inventory','Cartesian-weight-pairs','measured-site-inventory','measured-site-crosscheck','site-separate-price'))
        price=fee+overhead+sum(a*b for a,b in zip(rates,tail))
        site=res['two_axis_specific_site'];separate_price=site['conditional_separate_seconds_including_setup']
        bare={}
        if (WORK/'B21-bare-site-measured-support.json').is_file():
            sc=local('bare-site-measured-support');graph=float(F(sc['exact_total_from_archived_decimal_rates']))
            setup=fee+sum(local('time-'+j)['wall_seconds'] for j in ('site-separate-price','site-separate-check','Cartesian-weight-pairs','measured-site-inventory','bare-site-measured-support'))
            separate_price=graph+setup
            bare=dict(transferred_graph_seconds=graph,conservative_setup_seconds=setup,unchanged_and_repriced_signatures=[sc['unique_symbol_signatures']-sc['changed_signatures'],sc['changed_signatures']],retained_orbits=sc['aggregate_orbits_by_type'])
        selected=min(price,separate_price)
        res['measured_operator_site']=dict(actual_tree_profile_inventory=supported['actual_root_profiles_only'],
            plus_measured_polynomial_support=supported['root_profiles_and_polynomial_degrees'],plus_open_quantum_weight_pairs=n,
            classified_and_measured_matched_words=seen,remaining_compiled_inventory=tail,
            certified_zero_words_by_class=[a-b for a,b in zip(nc,n)],untimed_zero_words_excluding_measured=[a-b-c for a,b,c in zip(nc,n,[x-y for x,y in zip(measured,seen)])],
            additional_scaleless_survivors_outside_full_sews=null_outside,measured_setup_and_classification_seconds=fee+overhead,screening_only_seconds=overhead,
            compiled_seconds_with_measured_subrow_and_screen=price,selected_single_site_seconds=selected,
            separate_seconds=separate_price,separate_original_singleton_support=bare,change_from_original_selected_seconds=sep-selected,
            note='Every remaining word is priced at the original A22 event rate for this compiled representative. The full measured subrow setup is charged, including words subsequently certified zero; only surviving words outside that timed subrow are charged individually. This is a forecast for the supplied physical site.')
    print(record('measured-price-core' if core else 'measured-price',res,verify),oldpart,fee,updated,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--core',action='store_true');args=p.parse_args();main(args.verify,args.core)
