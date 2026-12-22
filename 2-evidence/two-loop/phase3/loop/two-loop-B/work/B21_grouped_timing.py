"""End-to-end timing for exactly two signed A22 grouped orbits, cold site and reusable open inputs."""
import argparse
from fractions import Fraction as F
import gzip
import os
from pathlib import Path
import subprocess
from statistics import median
from B21_common import AW,WORK,controls,record,timing,sha256,perf_counter,process_time,json
from B19_scratch import scratch
from B21_hessian import base
from B21_kernels import four_density,spin_data
from B21_polynomial import MAP,maps,rows
from B21_integrate import numerator,adapted,mean_and_covariance,integrate


def value(buf,den,ps):
    P=tuple(x+y for x,y in zip(*ps));du=(5,6,7,8,9,0,1,2,3,4,10)
    mass=sum(P[i]*P[k] for i,k in enumerate(du))
    cf=rows(buf);by=[]
    for o,p in enumerate(ps):
        pp=adapted(numerator(cf,p,P,0,o),F(1))
        jets=mean_and_covariance(pp,0,p,P,'outer')
        # In positive CS units the complete short bubble gives -1280/3 times the bubble covariance.
        by.append(F((-1)**o*(-1280),7*3*81*den)*integrate(jets,mass))
    return by


def main(verify):
    controls();start=perf_counter()
    doc=json.loads((WORK/'B21-site.json').read_bytes());ps=doc['momenta'][-2:]
    expected=json.loads((WORK/'B21-signed-short-path.json').read_bytes())
    with scratch('check-native-') as t:
        t=Path(t);env={**os.environ,'TEMP':str(t),'TMP':str(t)}
        compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe';exe=t/'B21Polynomial.exe'
        subprocess.run([compiler,'/nologo','/optimize+','/r:System.Numerics.dll','/out:'+str(exe),str(WORK/'B21Polynomial.cs')],cwd=WORK,env=env,check=True)
        maps(True);setup=perf_counter()
        bg=base();current=perf_counter()
        # Build the target Hessian from the currents solved here, including every stationary tree.
        D,den=four_density(doc,bg);density=perf_counter()
        E,_,_=spin_data(doc);spin=perf_counter()
        df=('\n'.join([str(den),*(f'{a} {b} {z}' for a,b,z in D)])+'\n').encode()
        sf=E.tobytes()
        (t/'spin.gz').write_bytes(gzip.compress(sf,compresslevel=3,mtime=0))
        (t/'density.gz').write_bytes(gzip.compress(df,compresslevel=3,mtime=0))
        ready=perf_counter();trials=[]
        for run in range(3):
            controls();t0=perf_counter();q=t/'out.txt'
            c=subprocess.run([exe,t/'spin.gz',t/'density.gz',MAP,q,'1'],cwd=WORK,env=env,capture_output=True,text=True,check=True)
            midway=perf_counter();by=value(q.read_bytes(),den,ps);end=perf_counter()
            assert 6*sum(by)==F(expected['labelled_sum_over_pi'])
            trials.append(dict(native_sew_seconds=midway-t0,exact_period_seconds=end-midway,wall_seconds=end-t0))
    tab=json.loads((AW/'A0012-grouped-price.json').read_bytes())['grouped_rate']
    unit=tab['10']
    report=dict(original_raw_site_SHA256=sha256((WORK/'B21-site.json').read_bytes()).hexdigest(),
       A22_grouped_orbits=2,oriented_marks_per_fixed_path=4,physical_path_roles=3,
       signed_orbits_over_pi=[str(v) for v in by],labelled_twelve_placements_over_pi=str(6*sum(by)),
       archived_rank_six_nine_wave_grouped_tariff_per_orbit=unit,two_orbit_tariff=2*unit,
       full_graph_row_tariff=4932144367.898962,
       coverage='Two reversal orbits among 7,476,831 grouped compiled ceilings. On this reading A22 selects the less expensive separate-symbol implementation at its rank-six maximum.')
    dh=record('grouped-timing',report,verify)
    clocks=dict(universal_compiler_and_basis_seconds=setup-start,stationary_currents_from_wave_inputs_seconds=current-setup,
        full_density_seconds=density-current,both_Pauli_kernels_seconds=spin-density,
        writing_reusable_open_inputs_seconds=ready-spin,warm_trials=trials,warm_median_seconds=median(x['wall_seconds'] for x in trials),
        first_pair_from_supplied_waves_seconds=ready-setup+trials[0]['wall_seconds'],
        first_pair_including_compiler_seconds=ready-start+trials[0]['wall_seconds'])
    print(dh,flush=True);timing('grouped-timing',clocks,verify)


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true');main(cli.parse_args().verify)

