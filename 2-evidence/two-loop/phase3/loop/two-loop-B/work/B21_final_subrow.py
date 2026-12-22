"""Final matched-family stopwatch, rigorous zero/unknown partition of the original inventory, and single-site tariffs."""
import argparse
from fractions import Fraction as F
from B21_common import WORK,controls,record,json
def R(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())
def main(verify):
    controls();prior=R('measured-price');hcc=R('physical-HCC-cubic-pair');hc=R('HCC-Cartesian-check')
    hcost=R('time-HCC-increment-benchmark');fee=prior['measured_from_wave_generator_seconds']+hcost['wall_seconds']
    inc=R('coordinate-path-inventory');cross=R('coordinate-path-crosscheck');site=R('measured-site-inventory')
    base=prior['compiled_event_inventories'];rates=prior['archived_physical_FP_grouped_rates'];support=inc['physical_FP_grouped_totals']
    n=list(prior['matched_measured_event_inventories']);n[0]+=hcc['A22_ungrouped_HCC_orbits']
    nz=list(prior['nonzero_integrals_in_each_class']);nz[0]+=hcc['nonzero_integrals']
    matched=list(cross['screened_survivors_among_measured']);matched[0]+=len(hc['original_two_axis_measured_HCC_masks'][-1])
    null=inc['extra_null_words'];loc=[x-y for x,y in zip(base,support)]
    extra=[x-(a-b)+z for x,a,b,z in zip(loc,n,matched,null)]
    unknown=[x-y-z for x,y,z in zip(support,matched,null)]
    assert all(x+y+z==w for x,y,z,w in zip(n,extra,unknown,base))
    assert n==[192,48,13269] and nz==[164,42,9675] and all(a<=b<=c for a,b,c in zip(nz,matched,n))
    sel=prior['measured_operator_site'];higher=['coordinate-incidences','physical-path-tables','coordinate-path-inventory','coordinate-path-crosscheck','null-channels','measured-site-crosscheck','spectator-crosscheck']
    validation=sum(R('time-'+s)['wall_seconds'] for s in higher)
    compiled=fee+validation+sum(v*z for v,z in zip(unknown,rates));separate=sel['separate_seconds']
    bare=sel['separate_original_singleton_support']['transferred_graph_seconds']
    chosen=min(compiled,separate);ref=prior['original_separate_row_seconds'];old=sum(a*b for a,b in zip(n,rates));g=R('graded-inventory')
    block=R('coefficient-density')['blocks'];cap=hcc['possible_per_side'];nn=hcc['paired_and_pure_open_nonzeros']
    block['physical_HCC_cubic']=dict(nonzero=nn,possible=[cap,cap],fraction=[str(F(a,cap)) for a in nn],
        masks=64,basis='paired and pure open Maxwell metric derivatives on all allowed two-end assignments, each with 66 metric and two 330-dimensional four-form slots')
    sums={k:F(v) for k,v in prior['signed_subrows_over_pi'].items()};sums['physical_HCC']=F(hcc['signed_total_over_pi'])
    assert all(sums.values()) and sum(sums.values())
    spec=R('free-endpoint-spectrum')['spectra'][0]['fields_paired_and_split_external_spinor_counts']
    remain=[z for z in spec if (z[0],z[1]) not in [(0,'HCS'),(0,'HCC'),(1,'Cww')]]
    res=dict(original_A22_compiled_inventories=base,matched_full_sews=n,nonzero_full_sews=nz,conditional_compiled_survivors_in_measured_families=matched,
        matched_signed_components_over_pi={k:str(v) for k,v in sums.items()},matched_signed_total_over_pi=str(sum(sums.values())),
        original_A22_tariff_matched_seconds=old,measured_from_waves_worker_seconds=fee,matched_speedup=old/fee,
        distinct_timing_stages=dict(continuous_core=prior['continuous_core_wall_seconds'],
            checkpointed_odd_sum=prior['incremental_complete_extension_seconds']['odd']['seconds'],
            checkpointed_central_sum=prior['incremental_complete_extension_seconds']['central']['seconds'],
            continuous_HCC_increment=hcost['wall_seconds']),
        coefficient_density_by_block=block,original_weight_inventory_after_subtracting_sewn_families=[a-b for a,b in zip(base,n)],
        all_word_counts_by_grade=g['physical_FP_grouped_counts_by_number_of_Hessian_marks'],unmeasured_original_zero_mark_signatures=remain,
        site_zero_certificate=dict(open_slot_screened_zeros=loc,remaining_single_null_words_outside_full_sews=null,
            all_additional_exact_zeros_outside_full_sews=extra,unresolved_contractions_by_class=unknown,
            explicit_physical_component_paths_totals=support,difference_from_two_weight_inventories=[a-b for a,b in zip(site['physical_FP_grouped_totals'],support)],
            original_independent_coordinate_program_seconds=R('time-coordinate-path-inventory')['wall_seconds']),
        forecast=dict(A22_compiled=prior['original_compiled_row_seconds'],A22_selected_separate=ref,
            updated_compiled_charging_validation=compiled,additional_classification_worker_seconds=validation,
            updated_separate_graph_tariff=bare,updated_separate_charging_setup=separate,
            selected_representative_worker_seconds=chosen,selected_change_worker_seconds=ref-chosen,selected_reduction_fraction=(ref-chosen)/ref,
            generic_rank_six_cell_rows=prior['chosen_rank_six_cell_rows'],generic_A22_cell_cost=prior['chosen_original_cell_worker_seconds'],
            generic_A22_direct_project=prior['A22_direct_project_worker_seconds'],
            conditional_cell_if_every_row_admits_this_maximum=prior['chosen_rank_six_cell_rows']*chosen,
            conditional_project_if_new_cell_maximum_and_every_other_allocation_held=prior['A22_direct_project_worker_seconds']-prior['chosen_original_cell_worker_seconds']+prior['chosen_rank_six_cell_rows']*chosen),
        B19_reference=prior['B19_history'],site=R('site')['rank'],
        scope='A concrete supplied nine-wave product. Exact zeros outside the explicitly sewn families are disjoint from all counted sews. The unknown component of the compiled price retains archived event rates. The separate schedule uses independently checked single-particle Hessian supports and exact multiplicities for every bare stationary placement. The late HCC measurements are optional for this separate schedule. The two cell-wide counterfactuals require a common representative bound across the whole allocation, which the single site does not establish.')
    print(record('final-subrow',res,verify),n,nz,old,fee,old/fee,extra,unknown,compiled,separate,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

