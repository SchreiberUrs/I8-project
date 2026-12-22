"""Wall clock for all grouped two-switch words with zero or one extra Hessian on their line."""
import argparse
from fractions import Fraction
import subprocess
import sys
from B21_common import WORK, controls, record, timing, perf_counter, json

STAGES = (
    ('physical_waves_and_bosonic_trees', 'B21_site.py'),
    ('short_constituent_numerators', 'B21_kernels.py'),
    ('coordinate_maps_and_reference_polynomial', 'B21_polynomial.py'),
    ('reference_periods', 'B21_integrate.py'),
    ('signed_short_physical_and_FP_sum', 'B21_short_species.py'),
    ('literal_two_orbit_reference', 'B21_grouped_timing.py'),
    ('stationary_spinor_currents', 'B21_fermion.py'),
    ('metric_frames_and_flat_mixed_kernel', 'B21_mixed_inputs.py'),
    ('complete_mixed_Hessians', 'B21_mixed.py build'),
    ('two_switch_traces', 'B21_mixed.py sew'),
    ('two_switch_signed_integrals', 'B21_two_switch.py'),
    ('A22_word_filter', 'B21_inventory.py'),
    ('exterior_bosonic_Hessian', 'B21_outer_geometry.py'),
    ('scalar_triangle_independent_period_checks', 'B21_three_periods.py'),
    ('exterior_tensor_periods', 'B21_outer_weights.py'),
    ('middle_tensor_periods', 'B21_moment_bank.py'),
    ('curved_spin_Hessian_input', 'B21_spin_inputs.py'),
    ('full_curved_spin_Hessian', 'B21_spin.py'),
    ('all_exterior_orbits', 'B21_outer.py --masks all'),
    ('sum_exterior', 'B21_outer.py --aggregate'),
    ('all_middle_orbits', 'B21_center.py --masks all'),
    ('sum_middle', 'B21_center.py --aggregate'),
)

def read(name):
    return json.loads((WORK / ('B21-' + name + '.json')).read_bytes())

def classify():
    two = read('two-switch-integral')
    exterior = read('all-outer')
    middle = read('all-center')
    count = [read('subrow-inventory')['two_switch_orbits'], exterior['A22_grouped_orbits'], middle['A22_grouped_orbits']]
    nonzero = [two['nonzero_integrated_allocations'], exterior['nonzero_integrated_orbits'], middle['nonzero_integrated_orbits']]
    values = [Fraction(r['full_action_and_theta_over_pi']) for r in (two, exterior, middle)]
    assert count == [120, 3594, 2013] and nonzero == [85, 2360, 1215] and sum(values)
    return dict(orbit_counts=count, nonzero_counts=nonzero, signed_values_over_pi=list(map(str, values)),
        signed_total_over_pi=str(sum(values)), stages=[cmd for _,cmd in STAGES],
        boundaries='A single sequential stopwatch starts at the A22 fixture generator, reconstructs all required bosonic and one-spinor trees, rebuilds the five-species short identity, both mixed Hessians, the two relevant diagonal Hessians, the A22 flow filter and all shared scalar/tensor periods, contracts every retained zero/one-additional-mark word, and ends after the signed totals. The scripts independently compare regenerated results with the archived inputs at each boundary. The clock includes launches, file comparison, and the two-orbit reference used by the exterior equality check.')

def run(verify):
    start = perf_counter()
    costs = {}
    for name, specification in STAGES:
        controls()
        phase = perf_counter()
        from B21_extended_benchmark import checked
        checked(specification,True)
        costs[name] = perf_counter()-phase
        print(name, round(costs[name], 2), flush=True)
    result = classify()
    elapsed = perf_counter()-start
    print(record('grouped-benchmark',result,verify), flush=True)
    timing('grouped-benchmark',dict(stages_seconds=costs,wall_seconds=elapsed,
        three_contraction_stages_seconds=sum(costs[n] for n in ('two_switch_traces','all_exterior_orbits','all_middle_orbits'))),verify)

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--verify',action='store_true')
    p.add_argument('--base-only',action='store_true')
    a=p.parse_args()
    if a.base_only:run(a.verify)
    else:
        from B21_extended_benchmark import full
        full(a.verify,run)
