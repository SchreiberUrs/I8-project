"""A second, exact torus charge screen specific to the nine actual external waves, with a per-orbit validation."""
import argparse,gzip,os,subprocess
from collections import Counter,defaultdict
from fractions import Fraction as F
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,json,sha256
from B21_hessian import HS,BITS,dual
from B21_cartesian_check import read_chosen
from B21_pair_solve import OUT as TREES
from B21_kernels import save
from B21_mixed import CSC
from B19_scratch import scratch

RAW=WORK/'B21-spectator-A22-words.txt.gz'
def read(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())

def wave_weights():
    doc=read('site');q=doc['twice_charges'];axes=(4,2);p=doc['momenta']
    assert all(all(v[k]==v[dual[k]]==0 for k in axes) for v in p)
    def vec(i,k):return 2*(int(i==k)-int(i==dual[k]))
    def spin(i,k):
        a,s=divmod(i,32);return vec(a,k)+1-2*((s>>k)&1)
    def form(b,k):return -sum(vec(i,k) for i in range(11) if b>>i&1)
    totals=[0]*3
    for row in doc['currents']:
        m=row['mask'];w=[sum(q[j][i] for j in range(7) if m>>j&1) for i in range(2)]
        for ix,z in row['metric']:
            a,b=divmod(ix,11);assert [-vec(a,k)-vec(b,k) for k in axes]==w;totals[0]+=1
        for b in row['three_form']:
            assert [form(int(b),k) for k in axes]==w;totals[0]+=1
    for leg,case in enumerate(read('fermion-trees')['cases']):
        for tm,vs in case['currents'].items():
            m=int(tm);w=[q[7+leg][i]+sum(q[j][i] for j in range(7) if m>>j&1) for i in range(2)]
            for ix,z in vs:assert [spin(ix,k) for k in axes]==w;totals[1]+=1
    rr=read_chosen(TREES,[1]*256,{2*m for m in range(128)})
    for m in range(128):
        w=[q[7][i]+q[8][i]+sum(q[j][i] for j in range(7) if m>>j&1) for i in range(2)]
        for x in rr[2*m][1][0]:
            if x<66:a,b=HS[x];got=[-vec(a,k)-vec(b,k) for k in axes]
            else:got=[form(BITS[x-66],k) for k in axes]
            assert got==w;totals[2]+=1
    return totals

def parse(raw):
    out=defaultdict(set);bounded=None
    for line in raw.splitlines():
        z=list(map(int,line.split()))
        if z[0]==11:bounded=z[1:]
        elif z[-1]:out[z[0]].add(tuple(z[1:-1]))
    assert bounded;return out,bounded

def inventory(verify):
    tic=perf_counter();controls();checks=wave_weights();q=read('graded-inventory')['secondary_spectator_totals']
    src=(WORK/'B21Orbit.cs').read_text(encoding='utf-8-sig')
    for a,b in [('Set("k",1)','Set("k",2)'),('var weights=new[]{w};','var weights=new[]{w,new[]{0,0,0,0,0,2,-2,1,-1}};'),
               ('1369715540L,435839835L,7476831L',','.join(str(v)+'L' for v in q))]:
        assert src.count(a)==1;src=src.replace(a,b)
    with scratch('check-native-') as tmp:
        f=tmp/'Orbit.cs';f.write_text(src,encoding='utf8');exe=tmp/'Spec.exe';out=tmp/'rows.txt';env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp)}
        subprocess.run([CSC,'/nologo','/optimize+','/main:B21Orbit','/out:'+str(exe),f,AW/'A0022Flow.cs'],env=env,cwd=TRACK,check=True)
        subprocess.run([exe,out],cwd=TRACK,env=env,check=True);raw=out.read_bytes().replace(b'\r\n',b'\n')
    tab,b=parse(raw);assert read('graded-inventory')['secondary_spectator_counts_by_marks'][2][1:4]==b
    save(RAW,raw,verify);split=Counter((r,f,g) for m,u,r,f,g in tab[9])
    res=dict(tree_coordinate_weight_checks=checks,physical_FP_grouped_totals=q,grouped_one_two_three=b,
        two_switch=len(tab[2]),two_even=len(tab[6]),three_two_Pauli=len(tab[3]),three_form=len(tab[8]),coupled_even=sum(split.values())-split[1,0,0],
        central_HH=split[1,0,0],odd_metric=len(tab[10]),measured_free_physical=len(tab[4]),measured_free_FP=len(tab[5]),
        original_automaton_source_sha256=sha256((AW/'A0022Flow.cs').read_bytes()).hexdigest(),membership_sha256=sha256(raw).hexdigest(),
        definition='All supplied external momenta have zero components on the spectator Witt pair e2,e7. The fixed two-normal projector lies in span(e4,e9,e10), so it commutes with this second torus. Each external wave and every nonzero component of every proper stationary current has the claimed simultaneous weights. A22 tracks the two coordinate charges jointly using its unchanged local derivative bound and propagator transfers. Failure of this additional necessary support test proves a zero for these particular waves. Other representatives of the original one-axis weight profile need not be eigenvectors of this torus.')
    print(record('spectator-inventory',res,verify),q,b,checks,flush=True);timing('spectator-inventory',dict(wall_seconds=perf_counter()-tic),verify)

def cross(verify,core_only=False,operator_screen=False):
    tic=perf_counter();src=RAW;name='spectator-inventory'
    if operator_screen=='component':
        from B21_coordinate_paths import WORDS
        src=WORDS;name='coordinate-path-inventory'
    elif operator_screen:
        from B21_compiled_site import WORDS
        src=WORDS;name='measured-site-inventory'
    tab,b=parse(gzip.decompress(src.read_bytes()));core=read('complete-subrow-benchmark');s=read(name)
    from B21_extension import receipt
    tests=Counter()
    def ok(kind,key,value):
        if value:
            assert key in tab[kind],('two-axis charge rejected a nonzero integrated orbit',kind,key);tests[kind]+=1
    for m,v in enumerate(read('physical-cubic-pair')['integral_by_first_spinor_boson_mask']):ok(4,(m,),F(v))
    for m in read('directed-fp-cubic-pair')['active_masks']:ok(5,(m,),1)
    for r in read('two-switch-integral')['individual_allocations']:ok(2,(r['spinor7_boson_mask'],),F(r['signed_one_orientation_over_pi']))
    for m,ls in enumerate(read('all-one-two-marks')['per_pair_boson_mask_signed_over_pi']):
        for f,v in enumerate(ls):ok(6,(m,f),F(v))
    for v in range(1,128):
        outer=defaultdict(F);middle=defaultdict(F)
        for line in gzip.decompress((WORK/'B21-outer'/('v%03d.txt.gz'%v)).read_bytes()).splitlines():
            _,m,o,sector,x,d,_=map(int,line.split());outer[m,1-o]+=F(x,d)
        for line in gzip.decompress((WORK/'B21-center'/('v%03d.txt.gz'%v)).read_bytes()).splitlines():
            _,m,sector,x,d,*_=map(int,line.split());middle[m]+=F(x,d)
        for (m,l),x in outer.items():ok(3,(v,m,l),x)
        for m,x in middle.items():ok(3,(v,m,2),x)
    for m in range(128):
        for stem,kind in [('three-form',8),('coupled',9)]:
            for line in gzip.decompress((WORK/('B21-'+stem)/('m%03d.txt.gz'%m)).read_bytes()).splitlines():
                if not line.startswith(b's '):continue
                z=list(map(int,line.split()[1:]));ok(kind,tuple(z[:3 if kind==8 else 5]),z[-2])
    measured=[s['measured_free_physical'],s['measured_free_FP'],sum(b)-s['central_HH']-s['odd_metric']]
    truth=list(core['nonzero_physical_FP_grouped'])
    if not core_only and receipt('odd').is_file():
        for v in range(1,128):
            for line in gzip.decompress((WORK/'B21-odd-metric'/('v%03d.txt.gz'%v)).read_bytes()).splitlines():
                if not line.startswith(b's '):continue
                vv,m,l,f,_,__,x,d=map(int,line.split()[1:])
                if f==0:ok(10,(v,m,l),x)
        measured[2]+=s['odd_metric'];truth[2]+=read('extension-odd')['grouped_nonzero']
    if not core_only and receipt('central').is_file():
        for m,u,n,c,q in read('all-central-HH')['all_orbits']:ok(9,(m,u,1,0,0),F(q))
        measured[2]+=s['central_HH'];truth[2]+=read('extension-central')['grouped_nonzero']
    assert truth==[tests[4],tests[5],sum(v for k,v in tests.items() if k not in (4,5))]
    res=dict(all_nonzero_matched_orbits=truth,screened_survivors_among_measured=measured,
        mixed_orbit_and_vertex_tests_by_inventory_code=dict(sorted(tests.items())),
        definition='All nonzero measured physical, directed FP, one/two-mark and integrated three-mark paths remain in the independent two-axis census. Membership is tested for every individually nonzero orbit, including each orientation and the sum of all allowed constituent terms.')
    name='coordinate-path-crosscheck' if operator_screen=='component' else 'measured-site-crosscheck' if operator_screen else ('spectator-crosscheck-core' if core_only else 'spectator-crosscheck')
    print(record(name,res,verify),measured,truth,flush=True);timing(name,dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=('inventory','check'));p.add_argument('--verify',action='store_true');p.add_argument('--core',action='store_true');p.add_argument('--measured',action='store_true');p.add_argument('--component',action='store_true')
    a=p.parse_args()
    if a.phase=='inventory':inventory(a.verify)
    else:cross(a.verify,a.core,'component' if a.component else a.measured)
