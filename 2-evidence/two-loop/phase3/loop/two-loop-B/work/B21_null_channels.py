"""Inventory every scaleless sunset with zero or one external null channel, including all three propagator species."""
import argparse,gzip,os,re,subprocess
from fractions import Fraction as F
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,json
from B21_graded_inventory import replace_once
from B21_compiled_site import source,RULES,WORDS
from B21_spectator import parse
from B21_mixed import CSC
from B19_scratch import scratch
def read(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())

def graded(src,joint):
    s='using System.Numerics;\n'+re.sub(r'\blong\b','BigInteger',src)
    for a,b in [('checked(u+kv.Value)','(u+(kv.Value<<64))'),
                ('v[0]=1;return v;','for(int j=1;j<N;j++)v[j]<<=64;v[0]=1;return v;'),
                ('P[1][1][full]+contacts[1][1][full]','P[1][1][full]+(contacts[1][1][full]<<64)'),
                ('static bool Local(int a,int b,int c,int m,out int d){', '''static int external;
    static bool Local(int a,int b,int c,int m,out int d){
        if(m!=0 && m!=full && (external==0 || (m!=external && m!=(full^external)))){d=-1;return false;}'''),
                ('word=t[1];','external=int.Parse(t[0]);word=t[1];')]:s=replace_once(s,a,b)
    return s

def main(verify):
    controls();t=perf_counter();s=read('site');p=s['momenta'];du=(5,6,7,8,9,0,1,2,3,4,10)
    px=[tuple(sum(v[j] for i,v in enumerate(p) if m>>i&1) for j in range(11)) for m in range(512)]
    null={m for m,k in enumerate(px) if sum(k[j]*k[du[j]] for j in range(11))==0}
    masks=[0]+[1<<i for i in range(9)]
    assert null==set(masks)|{511^m for m in masks}
    joint=read('measured-site-inventory');sets,_=parse(gzip.decompress(WORDS.read_bytes()))
    assert read('extension-central')['grouped_orbits']==243 and read('extension-odd')['grouped_orbits']==2106
    A=read('physical-cubic-pair');G=read('directed-fp-cubic-pair');g0=read('graded-inventory')
    ap=read('endpoint-inventory');gp=read('fp-endpoint-inventory');allowed=gp['directed_C_susy_ghost_pair_masks']
    groups=[(set(range(128)),set(allowed)),({m for m, in sets[4]},{m for m, in sets[5]})]
    runs=[];normal='4,-4,0,0,0,-2,-2,-1,1';side='0,0,0,0,0,2,-2,1,-1'
    with scratch('check-native-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp),'B21_ROOT_ONLY':'0','B21_POLY_ONLY':'0'}
        tab=tmp/'weights.txt';tab.write_bytes(gzip.decompress(RULES.read_bytes()));env['B21_SITE_FILTER']=str(tab)
        for j,raw in enumerate(((AW/'A0022Flow.cs').read_text(encoding='utf-8-sig'),source())):
            controls();src=tmp/('Flow%d.cs'%j);src.write_text(graded(raw,j),encoding='utf8');exe=tmp/('Flow%d.exe'%j)
            files=[src,WORK/'B21SiteRules.cs'] if j else [src]
            subprocess.run([CSC,'/nologo','/optimize+','/r:System.Numerics.dll','/out:'+str(exe),*files],env=env,cwd=TRACK,check=True)
            queries=''.join(str(m)+' HHHHHCCSS dressed tight 0 '+normal+(' '+side if j else '')+'\n' for m in masks)
            out=subprocess.run([exe],input=queries,env=env,cwd=TRACK,check=True,capture_output=True,text=True).stdout.splitlines();table=[]
            for m,line in zip(masks,out,strict=True):
                z=list(map(int,line.split()));assert z[0]==m and len(z)==4;rows=[]
                for n in z[1:]:
                    digits=[]
                    for i in range(3):n,k=divmod(n,1<<64);digits.append(k)
                    assert n==0;rows.append(digits)
                table.append(rows)
            by=[[sum(x[a][i] for x in table[1:])-8*table[0][a][i] for i in range(3)] for a in range(3)]
            assert all(v>=0 for r in by for v in r)
            ph,fp=groups[j];pm=[m for m in ph if (128|m) in null];gm=[m for m in fp if (384|m) in null]
            assert all(not F(A['integral_by_first_spinor_boson_mask'][m]) for m in pm)
            assert all(not F(G['signed_value_per_pair_boson_mask'][m]) for m in gm)
            overlap=[len(pm),len(gm),sum(by[2])]
            totals=list(map(sum,by));new=[a-b for a,b in zip(totals,overlap)];assert min(new)>=0
            runs.append(dict(admissible_words_by_type_and_Hessian_grade=by,total_scaleless=totals,intersection_with_explicitly_timed_families=overlap,more_zero_words_outside_those_families=new,one_vertex_and_nine_labelled_two_vertex_counts=table))
    res=dict(original_A22=runs[0],after_complete_local_operator_screen=runs[1],all_null_subset_masks=sorted(null),
        definition='The only subsets of these nine waves with zero squared transfer are empty, singleton, or their complements. For each singleton independently allow only its subset, complement, empty and full at any quantum vertex; remove the eight extra copies of each one-occupied-vertex graph. No resulting word can have more than two Hessian marks. With j=0,1,2 insertions the uncontracted two-loop tensor with r loop momenta has terms (P squared)^(8-j+h) times r-2h copies of P and h metric contractions in eleven dimensions. This follows by dimensions and the general one-vector tensor decomposition before taking the logarithmic residue. The numerator and the fixed normal projector can contract those open indices after the tensor reduction. P lies in the external plane, and proper tree factors are finite. At all zero or null transfers every such residue vanishes since 8-j+h is positive. The per-graph conclusion applies to each ghost sign and grouped or ungrouped parent individually.')
    print(record('null-channels',res,verify),[(a['total_scaleless'],a['more_zero_words_outside_those_families']) for a in runs],flush=True)
    timing('null-channels',dict(wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

