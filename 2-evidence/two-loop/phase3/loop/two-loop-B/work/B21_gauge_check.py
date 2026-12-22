"""Check H_RS D_SUSY identically on all bosonic masks and all 32 local ghost polarizations."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter
from B19_scratch import scratch
from B21_mixed import CSC,IN
from B21_spin import OPEN as H
from B21_ghost import OUT as G


def main(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as t:
        exe=t/'B21Gauge.exe';env={**os.environ,'TEMP':str(t),'TMP':str(t)}
        subprocess.run([CSC,'/nologo','/optimize+','/r:System.Numerics.dll','/main:B21Gauge','/out:'+str(exe),
                       WORK/'B21Mixed.cs',WORK/'B21Sew.cs',WORK/'B21Spin.cs',WORK/'B21Gauge.cs'],cwd=WORK,env=env,check=True)
        t1=perf_counter();subprocess.run([exe,IN,H,G],env=env,cwd=WORK,check=True)
    res=dict(routes=[[2,-1,1,3,2,1,2,1,-1,3,1],[1,2,-2,1,3,-1,2,3,-2,1,2]],background_masks=128,
             local_spinor_parameters=32,vector_spinor_components=352,exact_zero_scalar_residuals=2*128*32*352,
             identity='sum_{s+t=m} H_RS,s(k+P_t) D_SUSY,t(k) = 0 on the full bosonic classical background. H_RS is the un-gauge-fixed Euler Hessian with its CJS Pauli term. D_SUSY is the local spacetime gravitino variation in the symmetric vielbein gauge.')
    print(record('susy-generator-check',res,verify),flush=True)
    timing('susy-generator-check',dict(compile_seconds=t1-tic,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
