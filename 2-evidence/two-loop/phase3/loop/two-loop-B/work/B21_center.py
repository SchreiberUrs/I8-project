"""Assemble and integrate the same-line two-Pauli family with its complete intervening RS Hessian."""
import argparse
from fractions import Fraction as F
import gzip
import os
import subprocess
from B21_common import WORK,controls,record,perf_counter,sha256,json
from B19_scratch import scratch
from B21_mixed import CSC,IN,OPEN
from B21_polynomial import MAP
from B21_spin import OPEN as SPIN
from B21_moment_bank import OUT as MOM
from B21_kernels import save

SHARDS=WORK/'B21-center'
def path(v):return SHARDS/('v%03d.txt.gz'%v)


def native(selected,verify):
    controls();tic=perf_counter();SHARDS.mkdir(exist_ok=True)
    todo=selected if verify else [v for v in selected if not path(v).is_file()]
    if not todo:return
    with scratch('check-native-') as t:
        exe=t/'B21Center.exe';env={**os.environ,'TEMP':str(t),'TMP':str(t)}
        src=['B21Mixed.cs','B21Sew.cs','B21Spin.cs','B21Moment.cs','B21Center.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21Center','/out:'+str(exe),
                        *(WORK/f for f in src)],cwd=WORK,env=env,check=True)
        proc=subprocess.Popen([exe,IN,OPEN,MAP,MOM,SPIN,t,','.join(map(str,todo))],cwd=WORK,env=env,stdout=subprocess.PIPE,text=True)
        got=[];clocks={}
        try:
            for line in proc.stdout:
                print(line.rstrip(),flush=True)
                if line.startswith('middle boson mask '):
                    l=line.split();v=int(l[3]);clocks[v]=float(l[-1][:-1])
                    raw=(t/('v%03d.txt'%v)).read_bytes().replace(b'\r\n',b'\n')
                    assert len(raw.splitlines())==2*(1<<(7-v.bit_count()));save(path(v),raw,verify);got.append(v)
            assert proc.wait()==0 and sorted(got)==sorted(todo)
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
    if not verify:
        out=SHARDS/('time-'+str(min(todo))+'-'+str(max(todo))+'.json')
        if not out.exists():
            with out.open('x',encoding='utf8') as f:json.dump(dict(masks=todo,native_mask_seconds=clocks,elapsed_seconds=perf_counter()-tic),f,indent=2,sort_keys=True)


def aggregate(selected,name,verify):
    inv=json.loads((WORK/'B21-subrow-inventory.json').read_bytes())
    allowed={(v,m) for v,m,j in inv['three_switch_rows'] if j==2}
    full=[F(),F()];count=0;dig=[];by=[];probes=[]
    for v in selected:
        raw=gzip.decompress(path(v).read_bytes());dig.append([v,sha256(raw).hexdigest()]);ch={}
        for row in raw.splitlines():
            vv,m,s,n,d,act,probe,nn,dd=map(int,row.split());assert vv==v
            # Two RS propagator numerators, the canonical signed middle Hessian, and
            # the two inverse Pauli switches plus inverse middle mark in real conventions.
            val=F(-1280*n,3*81**2*d);full[s]+=6*val
            if val:assert (v,m) in allowed,(v,m)
            ch.setdefault(m,[]).append(val)
            if probe:probes.append([v,m,s,str(F(nn,dd))])
        nn=sum(bool(sum(ls)) for ls in ch.values());count+=nn;by.append([v,nn])
    n=sum(v in selected for v,m in allowed)
    res=dict(masks=selected,A22_grouped_orbits=n,nonzero_integrated_orbits=count,by_mask=by,Cartesian_raw_holdouts=probes,
        six_labelled_kinetic_and_zero_order_over_pi=list(map(str,full)),six_labelled_total_over_pi=str(sum(full)),
        full_action_and_theta_over_pi=str(-sum(full)/192),decoded_shard_sha256=dig,
        definition='Both physical Pauli switches dress the C-to-C long line; every other labelled boson either dresses a switch or the single intervening full Rarita-Schwinger action Hessian. The latter contains all tangent-frame principal, spin-connection and Pauli flux terms on its background subset. The complete signed short self-energy and both long spin propagator factors are included. All three path roles and both spin orientations are included.')
    print(record(name,res,verify),n,count,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--masks',default='all');p.add_argument('--verify',action='store_true');p.add_argument('--aggregate',action='store_true');p.add_argument('--label',default='all-center')
    a=p.parse_args();s=list(range(1,128)) if a.masks=='all' else sorted(set(map(int,a.masks.split(','))))
    assert min(s)>0 and max(s)<128
    if a.aggregate:aggregate(s,a.label,a.verify)
    else:native(s,a.verify)
