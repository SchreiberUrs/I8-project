"""Three-mark grouped diagrams with separate external spinors and an intervening graviton and RS line."""
import argparse
from fractions import Fraction as F
import gzip
import os
import subprocess
from B21_common import WORK,controls,record,perf_counter,sha256,json
from B21_mixed import IN,CSC,OPEN as MIX
from B21_form import OPEN as PURE
from B21_metric_spin import OPEN as SH
from B21_kernels import save
from B19_scratch import scratch

ROOT=WORK/'B21-odd-metric';MOM=WORK/'B21-odd-metric-moments.bin.gz'
def path(v):return ROOT/('v%03d.txt.gz'%v)

def native(sel,verify,rebuild=False):
    controls();tic=perf_counter();ROOT.mkdir(exist_ok=True);todo=sel if verify or rebuild else [v for v in sel if not path(v).is_file()]
    if not todo:return
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'OddMetric.exe';fp=t/'mom.txt'
        ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta']
        mm=[[sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]+ps[-2:]
        fp.write_text('\n'.join(' '.join(map(str,v)) for v in mm)+'\n',encoding='ascii')
        src=['B21Mixed.cs','B21Sew.cs','B21Moment.cs','B21ThreeForm.cs','B21Coupled.cs','B21OddMetric.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21OddMetric','/out:'+str(exe),
                       *(WORK/n for n in src)],env=env,cwd=WORK,check=True)
        pr=subprocess.Popen([exe,IN,PURE,SH,MIX,MOM,fp,t,','.join(map(str,todo))],env=env,cwd=WORK,stdout=subprocess.PIPE,text=True)
        times={}
        try:
            for line in pr.stdout:
                print(line.rstrip(),flush=True)
                if line.startswith('odd metric pure mask '):
                    z=line.split();v=int(z[4]);times[v]=float(z[-1][:-1])
                    data=(t/('v%03d.txt'%v)).read_bytes().replace(b'\r\n',b'\n')
                    assert sum(q.startswith(b's ') for q in data.splitlines())==2*(1+(v in (32,96,127)))*(1<<(7-v.bit_count()))
                    save(path(v),data,verify)
            assert pr.wait()==0 and sorted(times)==sorted(todo)
        finally:
            if pr.poll() is None:pr.terminate();pr.wait()
    if not verify:
        out=ROOT/('time-%d-%d.json'%(min(todo),max(todo)))
        if not out.exists():
            with out.open('x',encoding='utf8') as f:json.dump(dict(masks=todo,native_mask_seconds=times,elapsed_seconds=perf_counter()-tic),f,indent=2,sort_keys=True)

def aggregate(sel,name,verify):
    from B21_outer import path as outer_path
    words=json.loads((WORK/'B21-coupled-mark-inventory.json').read_bytes())
    allowed={tuple(q) for q in words['one_pure_metric_form_transition_two_single_fermion_switches'] if q[0] in sel}
    val=[F(),F()];nn=[0,0];dig=[];per=[];hold=[];checks=[];cycles=0
    for v in sel:
        controls();raw=gzip.decompress(path(v).read_bytes());dig.append([v,sha256(raw).hexdigest()]);refs={}
        if v in (32,96,127):
            for row in gzip.decompress(outer_path(v).read_bytes()).splitlines():
                _,m,o,s,x,d,_=map(int,row.split());refs[m,o]=refs.get((m,o),F())+F(x,d)
        cnt=[0,0]
        for line in raw.splitlines():
            z=line.split();a=list(map(int,z[1:]))
            if z[0]==b'q':hold.append(a);continue
            vv,m,l,f,n,c,x,d=a;assert vv==v;r=F(x,d);o=1-l
            if f==1:
                old=refs.pop((m,o));assert r==old,(v,m,l,str(r),str(old),str(r/old) if old else 'zero control')
                if r:checks.append([v,m,l,str(r)])
                continue
            # The generic canonical SC derivative is +M^t d/4. The reference two-SC path strips
            # 1/16; the full SH symbol is already an action derivative, leaving 1/4 on this path.
            q=(-1)**o*F(160,3*81)*r;cycles+=c
            if q:assert (v,m,l) in allowed,(v,m,l)
            val[l]+=q;nn[l]+=bool(q);cnt[l]+=bool(q)
        assert not refs;per.append([v,*cnt])
    if len(sel)==127:assert all(nn) and all(val) and len(checks)>10
    res=dict(mask_set=sel,A22_grouped_orbits=len(allowed),nonzero_integrals=sum(nn),nonzero_by_spinor_order=nn,
        values_by_spinor_order_over_pi=list(map(str,val)),full_action_and_theta_over_pi=str(sum(val)),
        counts_by_pure_boson_mask=per,decoded_shard_sha256=dig,Cartesian_contraction_holdouts=hold,
        independent_nonzero_recovered_exterior_CC_orbits=checks,nonempty_closed_component_cycles=cycles,
        definition='The long form propagator changes to a graviton at its purely bosonic mark, then to a gravitino at the metric-spin mark, then back to a form at a Pauli switch. Both assignments of the odd external labels and every remaining boson allocation are included. The full canonical metric-spin Hessian, the complete de Donder trace subtraction, the real RS inverse, and the five signed short-bubble species enter. Replacing the intermediate graviton by a form recovers the independent Maxwell plus CS Euler-path integrations for every allocation at three pure masks, including both odd orientations.')
    print(record(name,res,verify),len(allowed),sum(nn),len(checks),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--masks',default='all');p.add_argument('--verify',action='store_true')
    p.add_argument('--rebuild',action='store_true');p.add_argument('--aggregate',action='store_true');p.add_argument('--label',default='all-odd-metric')
    a=p.parse_args();s=list(range(1,128)) if a.masks=='all' else sorted(set(map(int,a.masks.split(','))))
    assert min(s)>=1 and max(s)<128
    if a.aggregate:aggregate(s,a.label,a.verify)
    else:native(s,a.verify,a.rebuild)
