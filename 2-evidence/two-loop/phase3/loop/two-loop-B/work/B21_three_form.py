"""All three-mark grouped words with C along each segment and both spinors on the same mark."""
import argparse
from fractions import Fraction as F
import gzip
import os
import subprocess
from B21_common import WORK,controls,record,perf_counter,json,sha256
from B21_kernels import save
from B21_mixed import IN,CSC
from B21_form import OPEN as PURE
from B21_pair_form import OPEN as PAIR
from B21_three_form_periods import OUT as MOM
from B19_scratch import scratch

SHARDS=WORK/'B21-three-form'
def path(m):return SHARDS/('m%03d.txt.gz'%m)

def native(sel,verify,coupled=False,rebuild=False):
    from B21_boson_symbol import OPEN as HH
    controls();tic=perf_counter();root=WORK/'B21-coupled' if coupled else SHARDS;root.mkdir(exist_ok=True)
    target=lambda m: root/('m%03d.txt.gz'%m)
    todo=sel if verify or rebuild else [m for m in sel if not target(m).is_file()]
    if not todo:return
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21ThreeForm.exe';p=t/'p.txt'
        ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta']
        v=[[sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]
        v.append([a+b for a,b in zip(*ps[-2:])]);p.write_text('\n'.join(' '.join(map(str,z)) for z in v)+'\n',encoding='ascii')
        main='B21Coupled' if coupled else 'B21ThreeForm'
        sources=['B21Mixed.cs','B21Sew.cs','B21Moment.cs','B21ThreeForm.cs']+(['B21Coupled.cs'] if coupled else [])
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:'+main,'/out:'+str(exe),
                        *(WORK/n for n in sources)],env=env,cwd=WORK,check=True)
        inputs=[IN,PURE,PAIR,HH,WORK/'B21-extra-even-moments.bin.gz'] if coupled else [IN,PURE,PAIR,MOM]
        proc=subprocess.Popen([exe,*inputs,p,t,','.join(map(str,todo))],env=env,cwd=WORK,stdout=subprocess.PIPE,text=True)
        times={}
        try:
            for line in proc.stdout:
                print(line.rstrip(),flush=True)
                if line.startswith(('three form paired mask ','coupled even paired mask ')):
                    words=line.split();m=int(words[4]);times[m]=float(words[-1][:-1])
                    raw=(t/('m%03d.txt'%m)).read_bytes().replace(b'\r\n',b'\n')
                    k=7-m.bit_count();n=((8 if coupled else 3)*((1<<k)-2)//2) if k>=2 else 0
                    assert sum(z.startswith(b's ') for z in raw.splitlines())==n
                    save(target(m),raw,verify)
            assert proc.wait()==0 and sorted(times)==sorted(todo)
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
    if not verify:
        target=root/('time-%d-%d.json'%(min(todo),max(todo)))
        if not target.exists():
            with target.open('x',encoding='utf8') as f:json.dump(dict(masks=todo,native_mask_seconds=times,elapsed_seconds=perf_counter()-tic),f,indent=2,sort_keys=True)

def aggregate(sel,name,verify):
    allow={tuple(q) for q in json.loads((WORK/'B21-even-mark-inventory.json').read_bytes())['three_form_marks']}
    totals=[F(),F()];active=[0,0];rows=[];dig=[];probes=[];reverse=[];cycles=0
    for m in sel:
        raw=gzip.decompress(path(m).read_bytes());dig.append([m,sha256(raw).hexdigest()]);sub=[0,0]
        for s in raw.splitlines():
            v=s.split();z=list(map(int,v[1:]))
            if v[0]==b'q':probes.append(z);continue
            if v[0]==b'r':reverse.append([z[0],z[1],str(F(z[2],z[3]))]);continue
            mm,u,role,n,c,x,d=z;assert mm==m;cycles+=c
            a=-F(640*x,3*d)
            if a:assert (m,u,role) in allow,(m,u,role,a)
            sub[role]+=bool(a);totals[role]+=a
        for role in (0,1):active[role]+=sub[role]
        rows.append([m,*sub])
    n=[sum(1 for m,u,s in allow if m in sel and s==r) for r in (0,1)]
    if len(sel)==128:assert all(active) and all(totals)
    out=dict(paired_masks=sel,exterior_and_central_paired_mark_A22_orbits=n,nonzero_integrals_by_role=active,
        signed_role_sums_over_pi=list(map(str,totals)),full_action_and_theta_over_pi=str(sum(totals)),
        density_by_pair_boson_mask=rows,decoded_shard_sha256=dig,nonempty_Cartesian_index_cycles=cycles,
        polynomial_coefficient_holdouts=probes,independent_integrated_reverse_route=reverse,
        definition='All three marks are CC Hessians with full Maxwell and CS couplings. Both external gravitini lie on the same mark through stationary metric and form currents. The other two pure bosonic subsets are nonempty. Endpoint reversal places the two-spinor mark either first or in the middle with increasing pure-mask labels. All external bosons, both spinors, the five-species signed short self-energy, and every physical coordinate of the three-form propagators are retained. The third inverse insertion changes the common two-mark prefactor to -640/3. Remaining shifts are p at the first mark and minus the last transfer, and the third Hessian is evaluated at -k by variational transpose.')
    print(record(name,out,verify),n,active,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--masks',default='all');p.add_argument('--verify',action='store_true')
    p.add_argument('--aggregate',action='store_true');p.add_argument('--label',default='all-three-form')
    a=p.parse_args();s=list(range(128)) if a.masks=='all' else sorted(set(map(int,a.masks.split(','))))
    assert min(s)>=0 and max(s)<128
    if a.aggregate:aggregate(s,a.label,a.verify)
    else:native(s,a.verify)
