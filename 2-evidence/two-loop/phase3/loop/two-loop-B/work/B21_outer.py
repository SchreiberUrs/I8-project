"""Integrate rank-six C-to-C long paths with two dressed Pauli switches and a complete outer CC Hessian."""
import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
import os
import subprocess
from pathlib import Path
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B19_scratch import scratch
from B21_mixed import IN,OPEN,CSC
from B21_polynomial import MAP
from B21_outer_geometry import OUT as GEOM
from B21_outer_weights import OUT as WEIGHTS
from B21_three_periods import raw_maps
from B21_kernels import save

SHARDS=WORK/'B21-outer'


def path(v):
    return SHARDS/('v%03d.txt.gz'%v)


def native(selected,verify=False):
    controls();tic=perf_counter();SHARDS.mkdir(exist_ok=True)
    todo=selected if verify else [v for v in selected if not path(v).is_file()]
    if not todo:return
    with scratch('check-native-') as t:
        t=Path(t);exe=t/'B21Outer.exe';env={**os.environ,'TEMP':str(t),'TMP':str(t)}
        subprocess.run([CSC,'/nologo','/optimize+','/r:System.Numerics.dll','/main:B21Outer','/out:'+str(exe),
                        WORK/'B21Mixed.cs',WORK/'B21Sew.cs',WORK/'B21Outer.cs'],check=True,cwd=WORK,env=env)
        keys=t/'keys.txt';keys.write_text('\n'.join(' '.join(map(str,raw_maps(s))) for s in ('M','C'))+'\n',encoding='ascii')
        proc=subprocess.Popen([exe,IN,OPEN,MAP,keys,GEOM,WEIGHTS,t,','.join(map(str,todo))],cwd=WORK,env=env,stdout=subprocess.PIPE,text=True)
        got=[];elapsed={}
        try:
            for line in proc.stdout:
                print(line.rstrip(),flush=True)
                if line.startswith('pure boson mask '):
                    zv=line.split();v=int(zv[3]);elapsed[v]=float(zv[-1][:-1]);src=t/('v%03d.txt'%v)
                    blob=src.read_bytes().replace(b'\r\n',b'\n')
                    assert len(blob.splitlines())==4*(1<<(7-v.bit_count()))
                    save(path(v),blob,verify);got.append(v)
            assert proc.wait()==0 and sorted(got)==sorted(todo)
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
    if not verify:
        outfile=SHARDS/('time-'+str(min(todo))+'-'+str(max(todo))+'.json')
        if not outfile.exists():
            with outfile.open('x',encoding='utf8') as f:json.dump(dict(masks=todo,native_mask_seconds=elapsed,elapsed_seconds=perf_counter()-tic),f,indent=2,sort_keys=True)


def aggregate(selected,name,verify):
    inv=json.loads((WORK/'B21-subrow-inventory.json').read_bytes())
    allowed={tuple(v) for v in inv['three_switch_rows']}
    stats=Counter();amplitudes=[F(),F()];active_mask=[];hashes=[];flat=None
    for v in selected:
        raw=gzip.decompress(path(v).read_bytes());hashes.append([v,sha256(raw).hexdigest()])
        prev={}
        for row in raw.splitlines():
            vv,m,o,s,num,den,n=map(int,row.split());assert v==vv
            value=F((-1)**o*(-1280)*num,3*81*den)
            # Spinor 7 before spinor 8, with the CC mark before both (class 0) or after both (class 1).
            if value:assert (v,m,1-o) in allowed,(v,m,o,s,value)
            stats['nonzero_CS' if s else 'nonzero_Maxwell']+=bool(value)
            amplitudes[s]+=6*value;prev.setdefault((m,o),[]).append(value)
        count=sum(sum(xs)!=0 for xs in prev.values());active_mask.append([v,count])
        if v==127:flat=[sum(prev[0,j]) for j in (0,1)]
    reference=json.loads((WORK/'B21-grouped-timing.json').read_bytes())
    if flat is not None:assert flat==list(map(F,reference['signed_orbits_over_pi'])),(flat,reference)
    n=sum(1 for v,m,s in allowed if v in selected and s<2)
    res=dict(masks=selected,A22_grouped_orbits=n,nonzero_integrated_orbits=sum(z for _,z in active_mask),by_boson_mask=active_mask,
            raw_constituent_nonzeros=dict(stats),six_labelled_Maxwell_and_CS_over_pi=list(map(str,amplitudes)),
            six_labelled_total_over_pi=str(sum(amplitudes)),full_action_and_theta_over_pi=str(-sum(amplitudes)/192),
            independent_old_full_mark_orbits=list(map(str,flat)) if flat is not None else None,decoded_shard_sha256=hashes,
            scope='For each specified nonempty mask the full bosonic CC Hessian (Maxwell plus Chern-Simons) is at an exterior end of the same long line as both physical Pauli switches. Other bosonic marks distribute freely between the two fully dressed spinor switches. All short physical and commuting FP species, all path roles, orientations, and the common scalar periods are included.')
    print(record(name,res,verify),n,res['nonzero_integrated_orbits'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--masks',default='all');p.add_argument('--verify',action='store_true');p.add_argument('--aggregate',action='store_true');p.add_argument('--label',default='all-outer')
    a=p.parse_args();s=list(range(1,128)) if a.masks=='all' else sorted(set(map(int,a.masks.split(','))))
    assert min(s)>0 and max(s)<128
    if a.aggregate:aggregate(s,a.label,a.verify)
    else:native(s,a.verify)
