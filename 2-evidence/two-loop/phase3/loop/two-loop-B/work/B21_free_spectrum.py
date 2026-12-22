"""Decompose all retained unmarked-path sunset orbits by the three internal species and the two external-fermion roles."""
import argparse,os,subprocess
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,json
from B21_mixed import CSC
from B19_scratch import scratch

def main(verify):
    tic=perf_counter();controls();grades=json.loads((WORK/'B21-graded-inventory.json').read_bytes());out=[]
    with scratch('check-native-') as tmp:
        env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp)};exe=tmp/'Spectrum.exe'
        subprocess.run([CSC,'/nologo','/optimize+','/main:B21FreeSpectrum','/out:'+str(exe),WORK/'B21FreeSpectrum.cs',AW/'A0022Flow.cs'],cwd=TRACK,env=env,check=True)
        for dim,key in ((1,'physical_FP_grouped_counts_by_number_of_Hessian_marks'),(2,'secondary_spectator_counts_by_marks')):
            controls();p=tmp/('s%d.txt'%dim);subprocess.run([exe,p,str(dim)],cwd=TRACK,env=env,check=True)
            z=[list(map(int,x.split())) for x in p.read_bytes().splitlines()]
            tot=[sum(sum(r[-2:]) for r in z if r[1]==f) for f in (0,1)]
            assert tot==[grades[key][j][0] for j in (0,1)]
            a=next(r[-2:] for r in z if r[1:5]==[0,0,1,2]);b=next(r[-2:] for r in z if r[1:5]==[1,1,4,4])
            assert a==[0,128 if dim==1 else 112] and b==[48,0]
            out.append(dict(simultaneous_torus_charges=dim,physical_and_directed_FP_totals=tot,
                    fields_paired_and_split_external_spinor_counts=[[r[1],''.join('HCSvw'[v] for v in r[2:5]),*r[-2:]] for r in z]))
    print(record('free-endpoint-spectrum',dict(spectra=out,definition='Every unmarked-path physical sunset is determined by the unordered multiset of its three field species and the partition of the nine external labels between its two cubic ends. Fixing the end without leg 8 exhausts endpoint reversal. For directed FP, swapping the ends also swaps the two ghost species. Exact sums reproduce both independent zero-Hessian-mark counts. The measured HCS and Cww families exhaust their full path-species signatures.'),verify),out[0],flush=True)
    timing('free-endpoint-spectrum',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

