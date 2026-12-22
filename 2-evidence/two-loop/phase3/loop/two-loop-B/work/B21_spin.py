"""Build the complete affine Rarita-Schwinger Hessian and independently test its open Euler equations."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter,json
from B19_scratch import scratch
from B21_mixed import CSC,IN,payload
from B21_spin_inputs import OUT as INPUT

OPEN=WORK/'B21-affine-spin.bin.gz'


def main(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21Spin.exe';f=t/'spin.gz';info=t/'stats.txt'
        subprocess.run([CSC,'/nologo','/optimize+','/r:System.Numerics.dll','/main:B21Spin','/out:'+str(exe),
                       WORK/'B21Mixed.cs',WORK/'B21Sew.cs',WORK/'B21Spin.cs'],cwd=WORK,env=env,check=True)
        ts=perf_counter()
        subprocess.run([exe,IN,INPUT,f,info],cwd=WORK,env=env,check=True)
        end=perf_counter();h,n=payload(f)
        if verify or OPEN.is_file():assert payload(OPEN)==(h,n)
        else:f.replace(OPEN)
        rows=[list(map(int,z.split())) for z in info.read_bytes().splitlines()]
    assert [r[0] for r in rows]==list(range(128))
    assert rows[0][1]==0 and all(z>0 for z in rows[0][3:])
    result=dict(affine_payload_SHA256=h,uncompressed_bytes=n,complete_entries_per_coefficient=352**2,
         world_routed_contravariant_momentum=[1,2,1,-1,3,2,-1,1,3,2,1],
         constant_routed_and_eleven_linear_counts=rows,
         nonzero_positive_mask_totals=[sum(r[j] for r in rows[1:]) for j in range(1,14)],
         full_seven_nonzeros=rows[-1][1:],
         graded_reversal_component_checks=128*352**2,open_stationary_vector_checks=256,open_Euler_scalar_checks=256*352,
         definition='H_m(k)=A_m+sum k_j K_m^j in the canonical Cartesian real CJS convention. A contains the full spin connection and the complete curved -P(F)/4; all eleven K coefficients are encoded exactly by the signed oriented triples and their 32 by 32 Clifford matrices. The archive stores A_m, then those 165 spin matrices per mask. Every entry satisfies H_m(k)^t=-H_m(-k-P_m), and applying the affine operator independently to both archived stationary spinors reproduces every proper Euler residual and both amputated sources. Flat linear gauges only change the unmarked free operator.')
    print(record('affine-spin',result,verify),rows[-1][:3],flush=True)
    timing('affine-spin',dict(compile_seconds=ts-tic,native_build_and_checks_seconds=end-ts,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
