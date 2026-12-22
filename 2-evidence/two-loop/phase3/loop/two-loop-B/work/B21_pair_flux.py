"""Metric derivative of the paired four-form Pauli covector in all 66 Cartesian metric slots."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter
from B21_mixed import CSC,IN,payload
from B21_pair_inputs import OUT as BIL
from B21_cubic_frames import OUT as FRAMES
from B21_cartesian_check import read_chosen
from B21_hessian import base,HS,subsets
from B21_frame import ETA
from B19_scratch import scratch
from flint import fmpq

OUT=WORK/'B21-pair-flux-metric.bin.gz'

def main(verify):
    tic=perf_counter();controls()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21PairFlux.exe';out=t/'flux.gz'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21PairFlux','/out:'+str(exe),
                        *(WORK/n for n in ('B21Mixed.cs','B21Sew.cs','B21PairFlux.cs'))],env=env,cwd=WORK,check=True)
        t1=perf_counter();subprocess.run([exe,IN,FRAMES,BIL,out],env=env,cwd=WORK,check=True);t2=perf_counter()
        h,n=payload(out);tab=read_chosen(out,[1]*(66*128),set(range(66*128)))
        old=read_chosen(BIL,[11,1,11,1]*128,{4*m+1 for m in range(128)})
        bg=base();metric={0:ETA,**{m:bg.h[m] for m in range(1,128)}};sizes=[]
        for m in range(128):
            controls();v={};sizes.append(sum(len(tab[128*j+m][1][0]) for j in range(66)))
            for s in subsets(m):
                A=metric[s]
                for j,(a,b) in enumerate(HS):
                    if A[a,b]:
                        d,row=tab[128*j+(m^s)];z=A[a,b]/d
                        for f,u in row[0].items():v[f]=v.get(f,0)+z*u
            dd,rr=old[4*m+1]
            assert {k:z for k,z in v.items() if z}=={k:fmpq(5*u,2*dd) for k,u in rr[0].items()},m
        if verify or OUT.exists():assert payload(OUT)==(h,n)
        else:out.replace(OUT)
    res=dict(raw_SHA256=h,raw_bytes=n,nonzero_variations_per_mask=sizes,exact_Weyl_component_checks=128*330,
         definition='Differentiates the Pauli four-form coefficient at fixed coordinate gravitini. The four-form reference wave, both tangent gravitini, and the volume all vary with the metric. In the spacetime-dependent direction H(x)=g(x) all outputs obey delta sigma=(5/2)sigma, since V, four inverse-frame factors, and two spinor frame factors have weights 11/2, -2, and -1.')
    print(record('pair-flux-metric',res,verify),sum(sizes),flush=True)
    timing('pair-flux-metric',dict(native_seconds=t2-t1,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

