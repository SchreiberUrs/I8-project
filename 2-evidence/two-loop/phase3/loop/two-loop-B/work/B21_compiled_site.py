"""Reprice the compiled row with the actual stationary trees and measured polynomial supports at this site."""
import argparse,gzip,os,subprocess
from collections import Counter
from itertools import combinations_with_replacement
from B21_common import AW,WORK,TRACK,controls,record,timing,perf_counter,json,sha256
from B21_graded_inventory import replace_once
from B21_separate_site import tree_types
from B21_spectator import parse
from B21_kernels import save
from B21_mixed import CSC
from B19_scratch import scratch

RULES=WORK/'B21-measured-site-rules.txt.gz'
WORDS=WORK/'B21-measured-site-words.txt.gz'
def read(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())

def profiles():
    f,_=tree_types();out=[{0}]+[set() for i in range(511)];scale=[100,10,1]
    for m in range(1,512):
        lo=m&-m;r=m^lo;s=r
        while True:
            b=lo|s
            for a in f.get(b,()):out[m].update(scale[a]+v for v in out[r^s])
            if not s:break
            s=(s-1)&r
    old=read('site-separate-price')['catalogue']
    full={sum(scale[a[0]] for a in row['root_signature']) for row in old}
    assert full==out[511]
    return out

def make_rules():
    root=profiles();lines=[[0,m,*sorted(k)] for m,k in enumerate(root)]
    units=[(i,) for i in range(11)];pairs=list(combinations_with_replacement(range(11),2))
    def monomial(v):
        return tuple(2*(v.count(t)-v.count(t+5)) for t in (4,2))
    def edge(m,a,b,co):
        if not m:return
        data={monomial(t) for t,c in co if c}
        data|={(-x,-y) for x,y in data}
        bits=sum(1<<((x//2+2)*5+y//2+2) for x,y in data)
        d=max((len(t) for t,c in co if c),default=-1)
        lines.append([1,m,a,b,d,bits])
    def poly(v,axes):return list(zip(axes,v,strict=True))
    for r in read('full-HH')['by_mask_constant_linear_quadratic_and_by_direction']:
        m,z,l,q,*u=r;assert sum(u[:11])==l and sum(u[11:])==q
        edge(m,0,0,[((),z)]+poly(u,units+pairs))
    for tag,key,offs in [('full-form-blocks','counts_by_mask_CH_constant_eleven_slopes_CC_eleven_slopes_66_principal',0),
                         ('pair-form-blocks','counts_by_mask',384)]:
        for m,z,*u in read(tag)[key]:
            edge(offs|m,0,1,[((),z)]+poly(u[:11],units));edge(offs|m,1,1,poly(u[11:],units+pairs))
    for m,z,e,*u in read('affine-spin')['constant_routed_and_eleven_linear_counts']:
        edge(m,2,2,[((),z)]+poly(u,units))
    gh=read('ghost-operators-cjs')
    for m,gen,z in gh['susy_generator_and_flat_gamma_trace']:edge(m,4,4,[((),z)])
    for m,z,*u in gh['vector_kinetic_and_eleven_slopes']:
        # k squared has total charge zero in every Witt pair.
        edge(m,3,3,[((10,10),z)]+poly(u,units))
    for l,m,z,*u in read('metric-spin-Hessian')['counts_by_leg_mask_constant_eleven_slopes']:
        edge((128<<l)|m,0,2,[((),z)]+poly(u,units))
    for l,m,z,_ in read('mixed-switches')['nonzeros_and_denominator_by_spinor_mask']:
        edge((128<<l)|m,1,2,[(t,z) for t in units])
    if (WORK/'B21-paired-HH.json').is_file():
        for m,z,l,q in read('paired-HH')['coefficient_density']:
            edge(384|m,0,0,[((),z)]+[(t,l) for t in units]+[(t,q) for t in pairs])
    physical=read('physical-cubic-pair')['cubic_component_nonzeros_by_leg_and_mask']
    for l,row in enumerate(physical):
        for m,z in enumerate(row):lines.append([2,(128<<l)|m,0,1 if z else -1])
    for m,x,y in read('directed-fp-cubic-pair')['pure_and_paired_open_symbol_nonzeros']:
        lines.extend([[2,m,1,1 if x else -1],[2,384|m,1,1 if y else -1]])
    k=[tuple(r[:4]) for r in lines if r[0]==1];assert len(k)==len(set(k))
    return ('\n'.join(' '.join(map(str,r)) for r in lines)+'\n').encode(),Counter(r[4] for r in lines if r[0]==1),list(map(len,root))

def source():
    src=(AW/'A0022Flow.cs').read_text(encoding='utf-8-sig')
    src=replace_once(src,'if(dressed)Profiles();','if(dressed)profiles=B21SiteRules.Roots;')
    src=replace_once(src,'return d>=0;','d=Math.Min(d,B21SiteRules.Ceiling(a,b,c,m));return d>=0;')
    src=replace_once(src,'string key=Key(a,b,-1,m,d)+":"+sg;','string key=Key(a,b,-1,m,d)+":"+sg+":"+m;')
    src=replace_once(src,' && (sg==0||support.Contains',' && B21SiteRules.Incidence(a,b,m,A[i],B[j]) && B21SiteRules.Possible(a,b,m,q[m,0]+A[i][0]+B[j][0],q[m,1]+A[i][1]+B[j][1]) && (sg==0||support.Contains')
    return src

def main(verify):
    controls();t=perf_counter();table,hist,pr=make_rules()
    from B21_weight_pairs import OUT as incidences
    table+=gzip.decompress(incidences.read_bytes());save(RULES,table,verify)
    src=source();cmd='actual HHHHHCCSS dressed tight 0 4,-4,0,0,0,-2,-2,-1,1 0,0,0,0,0,2,-2,1,-1\n'
    base=read('spectator-inventory');upper=base['physical_FP_grouped_totals']
    with scratch('check-native-') as tmp:
        f=tmp/'Measured.cs';f.write_text(src,encoding='utf8');tab=tmp/'choices.txt';tab.write_bytes(table)
        env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp),'B21_SITE_FILTER':str(tab)}
        def build(path,entry,files):
            subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/main:'+entry,'/out:'+str(path),
                           f,WORK/'B21SiteRules.cs',*files],check=True,env=env,cwd=TRACK)
        exe=tmp/'Flow.exe';build(exe,'A22Flow',[])
        def counts(root,poly):
            st=subprocess.run([exe],input=cmd,env={**env,'B21_ROOT_ONLY':str(int(root)),'B21_POLY_ONLY':str(int(poly))},cwd=TRACK,text=True,capture_output=True,check=True)
            y=st.stdout.split();assert y[0]=='actual';return list(map(int,y[1:]))
        roots=counts(True,True);coarse=counts(False,True);totals=counts(False,False)
        assert all(0<x<=c<=y<=z for x,c,y,z in zip(totals,coarse,roots,upper))
        orb=(WORK/'B21Orbit.cs').read_text(encoding='utf-8-sig')
        for l,r in [('Set("k",1)','Set("k",2)'),('var weights=new[]{w};','var weights=new[]{w,new[]{0,0,0,0,0,2,-2,1,-1}};'),
                     ('1369715540L,435839835L,7476831L',','.join(str(x)+'L' for x in totals))]:
            orb=replace_once(orb,l,r)
        g=tmp/'Orbit.cs';g.write_text(orb,encoding='utf8');exe=tmp/'Orbs.exe';build(exe,'B21Orbit',[g])
        dest=tmp/'orbs.txt';subprocess.run([exe,dest],env={**env,'B21_ROOT_ONLY':'0','B21_POLY_ONLY':'0'},cwd=TRACK,check=True)
        raw=dest.read_bytes().replace(b'\r\n',b'\n')
    save(WORDS,raw,verify);sets,bounded=parse(raw);old,_=parse(gzip.decompress((WORK/'B21-spectator-A22-words.txt.gz').read_bytes()))
    assert all(k in old and v<=old[k] for k,v in sets.items())
    split=Counter((r,f,g) for m,u,r,f,g in sets[9])
    res=dict(physical_FP_grouped_totals=totals,actual_root_profiles_only=roots,root_profiles_and_polynomial_degrees=coarse,two_axis_without_local_data=upper,
        grouped_one_two_three=bounded,central_HH=split[1,0,0],odd_metric=len(sets[10]),
        measured_free_physical=len(sets[4]),measured_free_FP=len(sets[5]),different_root_histograms_per_mask=pr,
        complete_local_Hessian_masks_by_highest_polynomial_degree=dict(sorted(hist.items())),
        root_and_polynomial_table_SHA256=sha256(table).hexdigest(),individual_word_membership_SHA256=sha256(raw).hexdigest(),
        definition='For every external subset, list the root histograms of all partitions into the actual nonzero stationary currents. For each fully constructed Hessian check the maximal derivative degree and the possible simultaneous charges of Cartesian virtual-momentum monomials with nonzero matrix coefficients. Admit both overall signs of a monomial weight to allow either covariant representation. Every external routing shift is neutral in the two Cartans. For a form/RS switch retain every one-derivative charge whenever the open four-form operator survives. The two measured cubic signatures additionally use their open support at each admissible mask. Other unknown local blocks keep the original A22 bounds. The measured Cartesian field-weight pairs additionally restrict each supported open Hessian. The unchanged weight propagator and graph quotient then give necessary support conditions on full compiled words.')
    print(record('measured-site-inventory',res,verify),roots,totals,bounded,flush=True)
    timing('measured-site-inventory',dict(wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
