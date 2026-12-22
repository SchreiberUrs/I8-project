"""Incremental single-worker timings from the continuous core for the two remaining three-mark sectors."""
import argparse
from datetime import datetime,timezone
from fractions import Fraction as F
from B21_common import WORK,controls,record,timing,perf_counter,json,sha256
from B21_extended_benchmark import checked

ODD=[
('all_metric_spinor_input','B21_metric_spin_inputs.py'),
('local_metric_spinor_derivatives','B21_metric_spin.py local'),
('full_metric_spinor_Hessian','B21_metric_spin.py build'),
('independent_metric_spinor_Euler_controls','B21_metric_spin_check.py'),
('odd_projected_periods','B21_odd_periods.py'),
('odd_pilot_sews','B21_odd_metric.py --masks 127,32 --rebuild'),
('independent_pilot_normalization','B21_odd_metric.py --masks 127,32 --aggregate --label odd-metric-pilot'),
('all_odd_sews','B21_odd_metric.py --masks all --rebuild'),
('sum_odd_sews','B21_odd_metric.py --aggregate'),
('dense_odd_controls','B21_odd_check.py')]
CENTRAL=[
('five_metric_principal_variations','B21_pair_hh_spin.py kinetic'),
('off_shell_Einstein_variations','B21_pair_hh_einstein.py prepare'),
('explicit_bilinear_spin_variations','B21_pair_hh_spin.py spin'),
('full_paired_central_Hessian','B21_pair_hh_einstein.py assemble'),
('direct_two_metric_Taylor_and_Einstein_checks','B21_central_hh_check.py'),
('all_central_paired_HH_sews_and_controls','B21_central_hh.py')]

def utc():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def load(name):return json.loads((WORK/('B21-'+name+'.json')).read_bytes())
def folders(stage):return WORK/('B21-extension-'+stage+'-stages')
def receipt(stage):
    return WORK/('B21-extension-'+stage+'.json')

def run(stage,verify,through=None):
    work=ODD if stage=='odd' else CENTRAL
    if through is not None:assert 1<=through<=len(work)
    paths=folders(stage);paths.mkdir(exist_ok=True);clocks={};started=utc();offset=perf_counter();resumed=[]
    for i,(name,spec) in enumerate(work):
        if through is not None and i>=through:return
        controls();fp=paths/('%02d-%s.json'%(i,name))
        if fp.is_file() and not verify:
            v=json.loads(fp.read_bytes());assert v['command']==spec;clocks[name]=v['seconds'];resumed.append(i);continue
        tic=perf_counter();begin=utc();print('begin',name,begin,flush=True);checked(spec,verify)
        seconds=perf_counter()-tic;clocks[name]=seconds;end=utc()
        if not verify:
            with fp.open('x',encoding='utf8') as f:json.dump(dict(command=spec,start_utc=begin,end_utc=end,seconds=seconds),f,sort_keys=True,indent=2)
        print('end',name,round(seconds,2),flush=True)
    name='all-odd-metric' if stage=='odd' else 'all-central-HH';x=load(name)
    expected=load('coupled-mark-inventory')['odd_metric_gravitino_switch_count' if stage=='odd' else 'missing_pair_middle_HH']
    assert x['A22_grouped_orbits']==expected and F(x['full_action_and_theta_over_pi'])
    result=dict(grouped_orbits=expected,grouped_nonzero=x['nonzero_integrals'],signed_total_over_pi=x['full_action_and_theta_over_pi'],
                measured_stages=work,read_boundary='All stages start from the physical waves, stationary trees, core Hessians and period banks already charged in the continuous core. The central HH calculation additionally reuses the separately timed metric-spin Hessian input and explicit metric-spin Hessian. Include that dependency whenever using the central timing.')
    print(record('extension-'+stage,result,verify),flush=True)
    timing('extension-'+stage,dict(wall_seconds_this_session=perf_counter()-offset,sum_successful_stage_seconds=sum(clocks.values()),
        stage_seconds=clocks,stages_resumed_from_identical_archived_outputs=resumed,session_start_utc=started,session_end_utc=utc()),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['odd','central']);p.add_argument('--verify',action='store_true');p.add_argument('--through',type=int)
    a=p.parse_args();run(a.stage,a.verify,a.through)
