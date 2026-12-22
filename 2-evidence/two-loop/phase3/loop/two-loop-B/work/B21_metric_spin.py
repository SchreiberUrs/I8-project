"""Build the affine metric-to-Rarita action Hessian, its local Weyl variation and both stationary stress tests."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter
from B21_mixed import CSC,IN,OPEN as MIX,payload
from B21_spin import OPEN as RS
from B21_metric_spin_inputs import OUT as INPUT
from B21_pair_sources import OUT as PAIR
from B19_scratch import scratch

LOCAL=WORK/'B21-metric-spin-local.bin.gz'
OPEN=WORK/'B21-metric-spin-Hessian.bin.gz'

def main(mode,verify):
    tic=perf_counter();controls();loc=mode=='local';name='metric-spin-local' if loc else 'metric-spin-Hessian';target=LOCAL if loc else OPEN
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'MetricSpin.exe';out=t/'out.gz';st=t/'stats.txt'
        src=['B21Mixed.cs','B21Sew.cs','B21Spin.cs','B21MetricSpin.cs']+([] if loc else ['B21SpinMetricBuild.cs'])
        entry='B21MetricSpin' if loc else 'B21SpinMetricBuild'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:'+entry,'/out:'+str(exe),
                        *(WORK/f for f in src)],cwd=WORK,env=env,check=True);t1=perf_counter()
        files=[RS,MIX,out] if loc else [LOCAL,PAIR,out,st]
        subprocess.run([exe,IN,INPUT,*files],cwd=WORK,env=env,check=True);t2=perf_counter();h,n=payload(out)
        if verify or target.exists():assert payload(target)==(h,n)
        else:out.replace(target)
        if loc:
            result=dict(decoded_SHA256=h,uncompressed_bytes=n,
                definition='Canonical variation of the curved RS/Pauli Euler operator at a fixed coordinate stationary gravitino. Per mask, per spinor, the archive has 121 independent input/output/volume/derivative-frame responses to X=E delta B and 11 times 55 spin connection covectors, with the open Pauli response on the physical flux. These are evaluated before any metric direction or virtual momentum is selected.')
        else:
            rows=[list(map(int,v.split())) for v in st.read_bytes().splitlines()];assert len(rows)==256
            counts=[[sum(row[2] for row in rows if row[0]==l),sum(sum(row[3:]) for row in rows if row[0]==l)] for l in (0,1)]
            result=dict(decoded_SHA256=h,uncompressed_bytes=n,counts_by_leg_mask_constant_eleven_slopes=rows,nonzero_constant_and_linear_by_leg=counts,
                full_Weyl_residuals=2*128*352,both_Grassmann_order_stress_components=2*127*66,
                definition='The full affine 352 by 66 Euler derivative with respect to each metric component on each single-gravitino background is supplied in the eleven lower virtual momentum coordinates. The test varies the constant coframe, differentiated coframe, Levi-Civita spin connection, both spinor vector frames, Pauli coupling and metric density. The full space-dependent metric variation H=g returns 4 times the Euler operator minus 3/2 times its Pauli response. On both physical spinors the open differentiated operator reproduces every independently obtained two-gravitino metric source with opposite Grassmann orders. The opposite metric/RS Hessian follows by variational transpose.')
    print(record(name,result,verify),result.get('nonzero_constant_and_linear_by_leg',''),flush=True)
    timing(name,dict(compile_seconds=t1-tic,native_seconds=t2-t1,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=('local','build'));p.add_argument('--verify',action='store_true')
    a=p.parse_args();main(a.mode,a.verify)

