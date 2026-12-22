"""Expand the paired spinor-background Hessians CH, HC and CC into exact arbitrary-momentum symbols."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter
from B21_mixed import CSC,payload
from B21_pair_geometry import OUT as GEOM
from B19_scratch import scratch

OPEN=WORK/'B21-pair-form-blocks.bin.gz'

def main(verify):
    tic=perf_counter();controls()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21PairForm.exe';out=t/'form.gz';info=t/'rows.txt'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21PairForm','/out:'+str(exe),
                        *(WORK/n for n in ('B21Mixed.cs','B21Sew.cs','B21Form.cs','B21PairForm.cs'))],cwd=WORK,env=env,check=True)
        t1=perf_counter();subprocess.run([exe,GEOM,out,info],cwd=WORK,env=env,check=True)
        h,n=payload(out);rows=[list(map(int,z.split())) for z in info.read_bytes().splitlines()]
        if verify or OPEN.exists():assert payload(OPEN)==(h,n)
        else:out.replace(OPEN)
    assert [r[0] for r in rows]==list(range(128))
    counts=[sum(r[1] for r in rows),sum(sum(r[2:13]) for r in rows),
            sum(sum(r[13:24]) for r in rows),sum(sum(r[24:]) for r in rows)]
    res=dict(decoded_SHA256=h,bytes=n,counts_by_mask=rows,all_mask_nonzeros_CH0_CH1_CC1_CC2=counts,
        definition='Complete form/form and both metric/form CJS Hessian blocks on every background mask carrying both physical gravitini. The full CC symbol is linear plus quadratic in the virtual covariant momentum. CH is affine and HC follows by graded variational reciprocity.')
    print(record('pair-form-blocks',res,verify),counts,flush=True)
    timing('pair-form-blocks',dict(compile_seconds=t1-tic,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

