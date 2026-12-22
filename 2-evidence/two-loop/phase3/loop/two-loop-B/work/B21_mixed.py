"""Assemble all C/psi Hessian coefficients on each single-spinor stationary background."""
import argparse
import gzip
import os
from pathlib import Path
import shutil
import subprocess
from B21_common import WORK,controls,record,timing,sha256,perf_counter,process_time,json
from B19_scratch import scratch

IN=WORK/'B21-mixed-inputs.bin.gz'
OPEN=WORK/'B21-mixed-switches.bin.gz'
TRACES=WORK/'B21-two-switch-traces.txt'
CSC=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'


def payload(path):
    d=sha256();size=0
    with gzip.open(path,'rb') as f:
        while True:
            buf=f.read(1024*1024)
            if not buf:break
            d.update(buf);size+=len(buf)
    return d.hexdigest(),size


def compile_native(t):
    exe=t/'B21Mixed.exe';env={**os.environ,'TEMP':str(t),'TMP':str(t)}
    subprocess.run([CSC,'/nologo','/optimize+','/r:System.Numerics.dll','/out:'+str(exe),WORK/'B21Mixed.cs',WORK/'B21Sew.cs'],cwd=WORK,env=env,check=True)
    return exe,env


def main(verify,mode):
    controls();start=perf_counter()
    with scratch('check-native-') as t:
        exe,env=compile_native(t);compiled=perf_counter()
        if mode=='build':
            out=t/'mixed.gz';stats=t/'stats.txt'
            subprocess.run([exe,'build',IN,out,stats],env=env,cwd=WORK,check=True)
            end=perf_counter();h,n=payload(out);rows=[list(map(int,z.split())) for z in stats.read_text().splitlines()]
            assert [(j,m) for j,m,*_ in rows]==[(j,m) for j in range(2) for m in range(128)]
            assert rows[0][2]==6592 and rows[128][2]==7696
            if verify or OPEN.exists():assert payload(OPEN)==(h,n)
            else:out.replace(OPEN)
            res=dict(raw_SHA256=h,raw_bytes=n,nonzeros_and_denominator_by_spinor_mask=rows,total_nonzeros=sum(x[2] for x in rows),
                     slots=2*128*330*352,definition='Open virtual four-form by vector-spinor Hessian of the Pauli action (overall -1/4 stripped) on each separately dressed physical gravitino. Includes stationary external currents, inverse frames on both spinors and all four virtual form indices, and the metric density; mask 127 excludes a resonant external-leg inverse.')
        else:
            out=t/'traces.txt';subprocess.run([exe,'sew',IN,OPEN,out],env=env,cwd=WORK,check=True)
            end=perf_counter();data=out.read_bytes().replace(b'\r\n',b'\n')
            if verify or TRACES.exists():assert TRACES.read_bytes()==data
            else:TRACES.write_bytes(data)
            rows=[list(map(int,z.split())) for z in data.splitlines()]
            assert len(rows)==266
            res=dict(data_SHA256=sha256(data).hexdigest(),contracted_rows=len(rows),
                     modes=['2n=2e4+e9','z=e10','e4 holdout','e9 holdout'],
                     columns=['mask on external spinor 7','direction','normal-normal C derivatives and RS(p)','first normal C derivative and RS(normal)','second normal C derivative and RS(normal)','common denominator'],
                     description='All 128 ordered complementary allocations of seven distinguishable boson waves on the two Pauli switches; reverse order explicit at five allocations. The two assignments with a singleton on one end have null transfer and are kept before amputation.')
        label='mixed-switches' if mode=='build' else 'two-switch-traces'
        print(record(label,res,verify),flush=True)
        timing(label,dict(compiler_seconds=compiled-start,native_run_seconds=end-compiled,wall_seconds=perf_counter()-start),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=('build','sew'));p.add_argument('--verify',action='store_true')
    a=p.parse_args();main(a.verify,a.mode)
