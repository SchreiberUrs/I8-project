"""All polynomial coefficients of the physical CC and metric/form Hessians, with full routed equality."""
import argparse
import gzip
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_hessian import K,HS,base,linear,convert,metric_column,Z,BITS
from B21_cartesian_check import I,read_chosen
from B21_mixed import IN,CSC,payload
from B21_boson_inputs import OUT as INPUT
from B21_outer_geometry import OUT as GEOM
from B19_scratch import scratch
from flint import fmpq

OPEN=WORK/'B21-full-form-blocks.bin.gz'


def archived_values(path):
    with gzip.open(WORK/'B21-boson-hessian.txt.gz','rb') as f:
        old=[{} for m in range(128)]
        for z in f:
            m,i,j,x=z.split();i=int(i)-66;j=int(j)-66
            if i>=0 and j>=0:old[int(m)][i,j]=fmpq(x.decode())
    # Stream one mask at a time; only the target routed matrix is retained.
    raw=memoryview(gzip.decompress(path.read_bytes()));at=0;count=0
    def i32():
        nonlocal at
        x=I.unpack_from(raw,at)[0];at+=4;return x
    def zint():
        nonlocal at
        n=i32();v=int.from_bytes(raw[at:at+n],'little',signed=True);at+=n;return v
    for m in range(128):
        controls();found={}
        for j,mult in enumerate([0]*12+[*K,*(K[a]*K[b] for a,b in HS)]):
            den=zint();scale=fmpq(mult,den)
            for i in range(165):
                n=i32()
                for _ in range(n):
                    col=i32();z=zint()
                    if m and mult:
                        key=i,col;found[key]=found.get(key,0)+scale*z
        if m:
            found={k:v for k,v in found.items() if v};assert found==old[m],(m,len(found),len(old[m]))
            count+=len(found)
    assert at==len(raw)
    return count


def main(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21Form.exe';out=t/'form.gz';st=t/'stats.txt'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21Form','/out:'+str(exe),
                       WORK/'B21Mixed.cs',WORK/'B21Sew.cs',WORK/'B21Form.cs'],env=env,cwd=WORK,check=True)
        t1=perf_counter();subprocess.run([exe,IN,GEOM,INPUT,out,st],cwd=WORK,env=env,check=True);t2=perf_counter()
        cc=archived_values(out);h,n=payload(out)
        if verify or OPEN.is_file():assert payload(OPEN)==(h,n)
        else:out.replace(OPEN)
        rows=[list(map(int,z.split())) for z in st.read_bytes().splitlines()]
    assert [r[0] for r in rows]==list(range(128)) and cc==442051
    totals=[sum(r[1] for r in rows[1:]),sum(sum(r[2:13]) for r in rows[1:]),
            sum(sum(r[13:24]) for r in rows[1:]),sum(sum(r[24:]) for r in rows[1:])]
    result=dict(decoded_payload_SHA256=h,raw_bytes=n,counts_by_mask_CH_constant_eleven_slopes_CC_eleven_slopes_66_principal=rows,
        positive_mask_nonzero_totals_CH0_CH1_CC1_CC2=totals,full_routed_CC_nonzero_check=cc,
        definition='For each of 128 masks the binary archive contains CH constant, its eleven slope matrices, the eleven CC slopes, and its 66 quadratic matrices in the 11 lower components of k. HC has zero constant and minus the transposed CH slopes. The CC constant vanishes. The Maxwell density gives both gradient factors; the CS flux gives the additional linear term. The evaluator compares every CC entry with the original simultaneous variation at K; the full mixed route was independently compared in the input receipt.')
    print(record('full-form-blocks',result,verify),totals,flush=True)
    timing('full-form-blocks',dict(compile_seconds=t1-tic,native_full_expansion_seconds=t2-t1,full_comparison_seconds=perf_counter()-t2,
           wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
