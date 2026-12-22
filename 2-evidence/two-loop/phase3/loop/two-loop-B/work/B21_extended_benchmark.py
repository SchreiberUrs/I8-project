"""A continuous, single-worker end-to-end stopwatch for the disjoint measured rank-six graph families."""
import subprocess
import sys
from fractions import Fraction as F
from B21_common import WORK,controls,record,timing,perf_counter,json

STAGES=(
    ('full_routed_bosonic_Euler','B21_boson_hessian.py'),
    ('full_bosonic_symbol_inputs','B21_boson_inputs.py'),
    ('all_metric_Hessians','B21_boson_symbol.py'),
    ('pure_mixed_and_form_Hessians','B21_form.py'),
    ('all_dressed_metric_variations','B21_cubic_frames.py'),
    ('two_spinor_bilinear_inputs','B21_pair_inputs.py'),
    ('two_spinor_variational_sources','B21_pair_sources.py'),
    ('stationary_two_spinor_trees','B21_pair_solve.py'),
    ('full_FP_operators','B21_ghost.py'),
    ('pure_SUSY_Noether_check','B21_gauge_check.py'),
    ('mixed_open_Cartesian_controls','B21_mixed_check.py'),
    ('middle_and_outer_Cartesian_checks','B21_cartesian_check.py'),
    ('all_physical_H_C_RS_cubic_directions','B21_cubic.py --directions all'),
    ('sum_ungrouped_physical_cubic','B21_cubic.py --aggregate'),
    ('physical_cubic_Cartesian_control','B21_cubic_check.py'),
    ('directed_FP_periods','B21_fp_periods.py'),
    ('directed_FP_geometry','B21_fp_inputs.py'),
    ('directed_FP_cubic_build_and_sew','B21_fp_cubic.py'),
    ('directed_FP_Cartesian_controls','B21_fp_cubic_check.py'),
    ('paired_Pauli_metric_flux','B21_pair_flux.py'),
    ('paired_bosonic_flux_density','B21_pair_geometry.py'),
    ('paired_form_Hessian','B21_pair_form.py'),
    ('two_even_mark_periods','B21_even_periods.py'),
    ('all_even_two_mark_sews','B21_even_two.py'),
    ('three_even_form_periods','B21_three_form_periods.py'),
    ('three_even_form_sews','B21_three_form.py --masks all'),
    ('sum_three_even_form','B21_three_form.py --aggregate'),
    ('even_Cartesian_checks','B21_even_check.py --three'),
    ('coupled_three_mark_inventory','B21_extra_inventory.py'),
    ('coupled_three_mark_periods','B21_three_form_periods.py --all-even'),
    ('coupled_three_mark_sews','B21_coupled.py --masks all --rebuild'),
    ('sum_coupled_three_mark','B21_coupled.py --aggregate'),
    ('coupled_three_mark_Cartesian_checks','B21_coupled_check.py'),
)

def checked(specification,verify):
    cmd=[sys.executable,'-X','utf8','-B',*specification.split()]
    if verify:cmd.append('--verify')
    for attempt in range(3):
        controls();p=subprocess.run(cmd,cwd=WORK,capture_output=True,text=True)
        if p.returncode==0:return
        out=p.stdout[-900:]+'\n'+p.stderr[-2500:]
        if '3225419877' not in out and p.returncode!=3225419877:raise RuntimeError(specification,out)
        print('native executable startup retry',attempt+1,specification,flush=True)
    raise RuntimeError(specification,out)

def read(name):
    return json.loads((WORK/('B21-'+name+'.json')).read_bytes())

def result():
    one=read('all-one-two-marks');outer=read('all-outer');mid=read('all-center');cc=read('all-three-form');ch=read('all-coupled-three')
    phys=read('physical-cubic-pair');fp=read('directed-fp-cubic-pair');words=read('coupled-mark-inventory')
    n=[one['complete_one_mark_orbits'],one['complete_two_mark_retained_orbits'],outer['A22_grouped_orbits'],mid['A22_grouped_orbits'],
       sum(cc['exterior_and_central_paired_mark_A22_orbits']),ch['A22_grouped_orbits']]
    nonzero=[0,one['complete_two_mark_nonzero_integrals'],outer['nonzero_integrated_orbits'],mid['nonzero_integrated_orbits'],
             sum(cc['nonzero_integrals_by_role']),ch['nonzero_integrals']]
    missing=words['odd_metric_gravitino_switch_count']+words['missing_pair_middle_HH']
    assert sum(n)+missing==sum(words['all_one_two_three_mark_grouped_A22_counts'])
    values=[F(one['one_and_two_mark_signed_total_over_pi']),F(outer['full_action_and_theta_over_pi']),F(mid['full_action_and_theta_over_pi']),
            F(cc['full_action_and_theta_over_pi']),F(ch['full_action_and_theta_over_pi'])]
    return dict(complete_grouped_by_family=n,grouped_nonzero_by_family=nonzero,
            complete_physical_FP_grouped_orbits=[phys['A22_physical_ungrouped_orbits'],fp['A22_directed_ungrouped_orbits'],sum(n)],
            nonzero_physical_FP_grouped=[phys['active_integrals'],fp['active_integrals'],sum(nonzero)],
            signed_subrows_over_pi=dict(physical_H_C_RS=phys['with_two_Pauli_action_factors_over_pi'],directed_FP=fp['full_signed_value_over_pi'],
                                        all_measured_grouped=str(sum(values))),remaining_three_mark_grouped_orbits=missing,
            additional_stages=[s for _,s in STAGES],
            boundary='The clock starts with the A22 rank-six wave generator, includes the complete grouped baseline and its common setup, rebuilds every other physical/FP/paired Hessian and sampled cubic geometry, and stops after the disjoint contractions, exact sums and independent Cartesian checks. Each native computation uses one thread. The clocks include interpreter/compiler launches, I/O and assertions. Pure common inputs are charged only once where the pipeline shares them. The program reruns the documented independent Euler check before using its reference tensors. The preparatory compiler/census smoke test precedes the full stopwatch, and all its scientific data are regenerated inside the timed path.')

def full(verify,baseline):
    if not verify:
        if not (WORK/'B21-coupled-mark-inventory.json').is_file():checked('B21_extra_inventory.py',False)
        if not (WORK/'B21-extra-even-moments.json').is_file():checked('B21_three_form_periods.py --all-even',False)
        if not (WORK/'B21-coupled/m004.txt.gz').is_file():checked('B21_coupled.py --masks 4,32,95',False)
    start=perf_counter();baseline(verify);base_time=perf_counter()-start;cost={}
    for name,spec in STAGES:
        controls();t=perf_counter()
        first=(name=='coupled_three_mark_sews' and not (WORK/'B21-all-coupled-three.json').is_file()) or (
            name=='sum_coupled_three_mark' and not (WORK/'B21-all-coupled-three.json').is_file()) or (
            name=='coupled_three_mark_Cartesian_checks' and not (WORK/'B21-coupled-Cartesian-check.json').is_file())
        checked(spec,verify or not first)
        cost[name]=perf_counter()-t;print(name,round(cost[name],2),flush=True)
    science=result();wall=perf_counter()-start;print(record('complete-subrow-benchmark',science,verify),flush=True)
    timing('complete-subrow-benchmark',dict(grouped_baseline_seconds=base_time,additional_stage_seconds=cost,wall_seconds=wall),verify)

