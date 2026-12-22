"""End-to-end stopwatch for all 120 retained A22 two-switch orbits, from the supplied nine waves."""
import argparse
from fractions import Fraction
import subprocess
import sys
from B21_common import WORK,controls,record,timing,perf_counter,json


def main(verify):
    controls();start=perf_counter();runs={}
    stages=[('stationary_curved_spinor_currents',['B21_fermion.py']),
            ('frame_and_flat_Pauli_input',['B21_mixed_inputs.py']),
            ('complete_two_mixed_Hessians',['B21_mixed.py','build']),
            ('both_cartesian_normal_traces',['B21_mixed.py','sew']),
            ('shared_periods_and_signed_sum',['B21_two_switch.py'])]
    for name,cmd in stages:
        controls();t=perf_counter()
        p=subprocess.run([sys.executable,'-B',*cmd,'--verify'],cwd=WORK,capture_output=True,text=True)
        if p.returncode:raise RuntimeError(p.stdout[-1000:]+p.stderr[-2000:])
        runs[name]=perf_counter()-t;print(name,runs[name],flush=True)
    s=json.loads((WORK/'B21-subrow-inventory.json').read_bytes())
    q=json.loads((WORK/'B21-two-switch-integral.json').read_bytes())
    a=json.loads((WORK/'B21-grouped-timing.json').read_bytes())
    n=s['two_switch_orbits'];tariff=float(a['archived_rank_six_nine_wave_grouped_tariff_per_orbit'])
    val=dict(measured_orbits=n,prior_A22_grouped_orbit_tariff_seconds=tariff,prior_price_seconds=n*tariff,
             nonzero=q['nonzero_integrated_allocations'],full_signed_result_over_pi=q['full_action_and_theta_over_pi'],
             boundary='Begins with nine supplied physical momenta and polarizations, reconstructs the bosonic solution and linear spinor currents, builds both complete mixed Hessians, evaluates all complementary allocations, and stops after the exact integrated and signed sum. Includes interpreter/compiler launches, disk receipts and equality checks. Counts each repeated common setup in the executable pipeline. The universal five-species short identity and period formulas are shared prerequisites.')
    print(record('two-switch-timing',val,verify),flush=True)
    timing('two-switch-timing',dict(stages_seconds=runs,wall_seconds=perf_counter()-start,
       from_shared_mixed_Hessians_seconds=runs[stages[-2][0]]+runs[stages[-1][0]],
       from_shared_spinor_trees_seconds=sum(runs[n] for n,_ in stages[1:])),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
