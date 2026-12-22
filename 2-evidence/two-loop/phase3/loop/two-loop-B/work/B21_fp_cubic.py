"""Sew the complete three-free-line directed C-SUSY-ghost family and apply its determinant sign."""
import argparse
from fractions import Fraction as F
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_mixed import CSC,IN,payload
from B21_fp_inputs import OUT as INPUT
from B21_kernels import save
from B19_scratch import scratch

OPEN=WORK/'B21-fp-cubic-open.bin.gz'
RAW=WORK/'B21-fp-cubic-traces.txt.gz'

def main(verify):
    tic=perf_counter();controls()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21FPCubic.exe';txt=t/'trace.txt';out=t/'open.gz'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21FPCubic','/out:'+str(exe),
                        *(WORK/n for n in ('B21Mixed.cs','B21Sew.cs','B21FPCubic.cs'))],cwd=WORK,env=env,check=True)
        t1=perf_counter();subprocess.run([exe,IN,INPUT,txt,out],cwd=WORK,env=env,check=True);t2=perf_counter()
        data=txt.read_bytes().replace(b'\r\n',b'\n');save(RAW,data,verify);h,n=payload(out)
        if verify or OPEN.exists():assert payload(OPEN)==(h,n)
        else:out.replace(OPEN)
    groups={}
    for line in data.splitlines():
        v=line.split();groups.setdefault(v[0].decode(),[]).append(list(map(int,v[1:])))
    tab=json.loads((WORK/'B21-fp-endpoint-inventory.json').read_bytes())['directed_C_susy_ghost_pair_masks']
    vals=[];active=[];components=[]
    for m,nonzero,x,den in groups['s']:
        assert len(vals)==m
        val=-F(x,144*den)
        if val:
            assert m in tab and m.bit_count()<6,(m,val)
            active.append(m)
        vals.append(val);components.append(nonzero)
    assert len(vals)==128 and sum(vals) and len(groups['d'])==128
    res=dict(A22_directed_ungrouped_orbits=len(tab),active_integrals=len(active),active_masks=active,
        full_signed_value_over_pi=str(sum(vals)),signed_value_per_pair_boson_mask=list(map(str,vals)),
        pure_and_paired_open_symbol_nonzeros=groups['d'],number_nonzero_moment_tensors=components,
        stripped_symbol_coordinate_holdouts=groups['q'],raw_Cartesian_contraction_holdouts=groups.get('t',[]),
        decoded_open_symbol_SHA256=h,decoded_open_bytes=n,decoded_trace_SHA256=sha256(data).hexdigest(),
        convention='One real three-form path and the oriented pair of commuting spinor FP paths connect two fixed-flat-gauge cubic endpoints. Exactly one endpoint is differentiated along the two-spinor metric current; individual odd fields cannot appear at a diagonal cubic C-ghost-ghost vertex. The full SUGRA flux is linear in C, so its two-spinor torsion correction is independent of this virtual C. All seven external bosons distribute between the ends. The two opposite form derivatives supply a minus and the oppositely directed ghost numerator supplies a second minus. The Gaussian commuting ghost contributes +Tr log D to -log Z. At second order this leaves -Tr(G delta D_pair G delta D_pure) after identifying both endpoint orders, with 1/12 at each stripped flux vertex. Amputated zero-channel integrals vanish by the positive mass powers in the exact periods.')
    print(record('directed-fp-cubic-pair',res,verify),len(tab),len(active),flush=True)
    timing('directed-fp-cubic-pair',dict(compile_seconds=t1-tic,native_build_and_contraction_seconds=t2-t1,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

