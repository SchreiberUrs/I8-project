"""Bilinear frame and Pauli flux covectors for the two external gravitini, in both Grassmann orders."""
import argparse
from io import BytesIO
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_mixed import CSC,IN,OPEN,payload
from B21_spin import OPEN as AFFINE
from B21_cubic_frames import coordinate_waves
from B21_kernels import save
from B21_mixed_inputs import matrix
from B19_scratch import scratch

OUT=WORK/'B21-pair-variations.bin.gz'


def main(verify):
    tic=perf_counter();controls()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21PairInputs.exe';wave=t/'wave.gz';out=t/'out.gz';buf=BytesIO()
        for leg in coordinate_waves():
            for x in leg:matrix(buf,[[(i,z) for i,z in enumerate(x.entries()) if z]])
        save(wave,buf.getvalue(),False)
        src=['B21Mixed.cs','B21Sew.cs','B21Spin.cs','B21PairInputs.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21PairInputs','/out:'+str(exe),
                       *(WORK/f for f in src)],env=env,cwd=WORK,check=True)
        t1=perf_counter();subprocess.run([exe,IN,OPEN,AFFINE,wave,out],env=env,cwd=WORK,check=True)
        h,n=payload(out)
        if verify or OUT.is_file():assert payload(OUT)==(h,n)
        else:out.replace(OUT)
    res=dict(decoded_SHA256=h,uncompressed_bytes=n,
         definition='L_j=K_j W_first on the complete bosonic background; the K_j are the symmetric principal matrices of the physical Rarita-Schwinger action. The paired four-form covector is -one quarter times M_first W_second. At every mask both orders are kept, permitting an independent antisymmetry check of the full derived sources.')
    print(record('pair-variations',res,verify),flush=True)
    timing('pair-variations',dict(preparation_seconds=t1-tic,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
