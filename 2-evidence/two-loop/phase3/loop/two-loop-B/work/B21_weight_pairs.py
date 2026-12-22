"""Exact endpoint weight pairs from the complete nonzero coordinate arrays of the polynomial Hessians."""
import argparse,os,subprocess
from collections import Counter
from B21_common import WORK,TRACK,controls,record,timing,perf_counter,sha256
from B21_mixed import CSC
from B21_kernels import save
from B19_scratch import scratch
OUT=WORK/'B21-Cartesian-weight-pairs.txt.gz'
def run(verify,tags=None):
    controls();tic=perf_counter();alltags=['HH','form','formp','SH','SC','RS','ghost']
    if (WORK/'B21-paired-HH.json').is_file():alltags.append('HHp')
    with scratch('check-native-') as tmp:
        env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp)};exe=tmp/'Weights.exe';out=tmp/'pairs.txt'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/out:'+str(exe),WORK/'B21WeightPairs.cs'],env=env,cwd=TRACK,check=True)
        ps=subprocess.run([exe,WORK,out,','.join(tags or alltags)],cwd=TRACK,env=env,text=True,stdout=subprocess.PIPE,check=True)
        print(ps.stdout,flush=True);raw=out.read_bytes().replace(b'\r\n',b'\n')
    if tags:return
    sizes=Counter();ns=Counter();seen=set()
    for line in raw.splitlines():
        z,m,a,b,*v=map(int,line.split());assert z==3 and v==sorted(set(v));key=(m,min(a,b),max(a,b))
        assert key not in seen;seen.add(key);s='%d%d'%(min(a,b),max(a,b));sizes[s]+=len(v);ns[s]+=1
    stats={};last=0
    for line in ps.stdout.splitlines():
        tag,total,_=line.split();stats[tag]=int(total)-last;last=int(total)
    save(OUT,raw,verify)
    result=dict(cartesian_nonzero_monomial_entries_checked=last,checks_by_block=stats,
        mask_species_blocks=len(seen),mask_blocks_by_species=dict(ns),distinct_ordered_quantum_weight_pairs_summed_over_masks=dict(sizes),
        supports_SHA256=sha256(raw).hexdigest(),definition='Each nonzero Cartesian coefficient supplies the actual weights of the two open virtual fields on the chosen two Cartans. Its external and two quantum weights sum to the signed charge of its loop-momentum monomial. Three-form and graviton coordinates use the covariant field weights; the coordinate Rarita field uses its world-vector and spin weights. For the Pauli switch each of the four possible exterior-derivative insertions is resolved explicitly; each compressed RS triple is expanded into all six ordered kinetic components. The adjoint vector and spinor ghost weights are dual to the ordinary field; the flow checker admits both orders conservatively. All input momenta have zero charge on both Cartans, so shifting the loop routing preserves this support.')
    print(record('Cartesian-weight-pairs',result,verify),last,flush=True);timing('Cartesian-weight-pairs',dict(wall_seconds=perf_counter()-tic),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--tags')
    a=p.parse_args();run(a.verify,a.tags.split(',') if a.tags else None)

