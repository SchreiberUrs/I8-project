"""One uninterrupted replay clock for the HCC extension after the previously charged stationary and local operators."""
import argparse
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_extended_benchmark import checked
SUPPORT=['B21_graded_inventory.py','B21_spectator.py inventory','B21_separate_site.py','B21_weight_pairs.py','B21_compiled_site.py']
PHYSICAL=['B21_hcc_inputs.py','B21_hcc.py','B21_hcc.py --aggregate','B21_hcc_check.py']
def main(verify):
    controls();t=perf_counter();clocks={}
    for s in SUPPORT+PHYSICAL:
        start=perf_counter();checked(s,True);clocks[s]=perf_counter()-start;print(s,round(clocks[s],2),flush=True)
    x=json.loads((WORK/'B21-physical-HCC-cubic-pair.json').read_bytes());q=json.loads((WORK/'B21-HCC-Cartesian-check.json').read_bytes())
    assert len(q['original_two_axis_measured_HCC_masks'][0])==x['A22_ungrouped_HCC_orbits']
    res=dict(graphs=x['A22_ungrouped_HCC_orbits'],nonzero=x['nonzero_integrals'],signed_total_over_pi=x['signed_total_over_pi'],
        stages=SUPPORT+PHYSICAL,definition='A continuous single-worker stopwatch reconstructs the two-axis membership rules used by the final HCC validation, recompiles every open Maxwell cubic direction and integrates every two-form-line allocation. The existing stationary perturbiner, Hessians and four-form density are prerequisites charged once in the continuous core and the odd/central extensions. All code, compiler starts, I/O and independent controls are inside the stopwatch.')
    wall=perf_counter()-t;print(record('HCC-increment-benchmark',res,verify),flush=True)
    timing('HCC-increment-benchmark',dict(wall_seconds=wall,stage_seconds=clocks,classification_stages_seconds=sum(clocks[s] for s in SUPPORT),
        physical_stages_seconds=sum(clocks[s] for s in PHYSICAL)),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

