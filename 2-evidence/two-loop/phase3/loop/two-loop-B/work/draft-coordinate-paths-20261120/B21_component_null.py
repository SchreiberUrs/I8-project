"""Recognize all remaining single-null-channel graphs after the fully indexed physical-path test."""
import argparse,gzip,os,subprocess
from B21_common import WORK,TRACK,controls,record,timing,perf_counter,json
from B21_compiled_site import RULES
from B21_coordinate_paths import cartsource,INC,PROP
from B21_graded_inventory import replace_once
from B21_mixed import CSC
from B19_scratch import scratch
def R(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())
def main(verify):
    controls();t=perf_counter();src=cartsource()
    src=replace_once(src,'static bool Local(int a,int b,int c,int m,out int d){','''static int selectedExternal;
    static bool Local(int a,int b,int c,int m,out int d){
        if(m!=0 && m!=full && (selectedExternal==0 || (m!=selectedExternal && m!=(full^selectedExternal)))){d=-1;return false;}''')
    src=replace_once(src,'word=t[1];','selectedExternal=int.Parse(t[0]);word=t[1];')
    masks=[0]+[1<<i for i in range(9)]
    with scratch('check-native-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp),'B21_SITE_FILTER':str(tmp/'rules.txt'),'B21_ROOT_ONLY':'0','B21_POLY_ONLY':'0','B21_LOCAL_COORDINATES':str(INC),'B21_FREE_COORDINATES':str(tmp/'prop.bin')}
        (tmp/'rules.txt').write_bytes(gzip.decompress(RULES.read_bytes()));(tmp/'prop.bin').write_bytes(gzip.decompress(PROP.read_bytes()))
        f=tmp/'Flow.cs';f.write_text(src,encoding='utf8');exe=tmp/'Null.exe'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/main:A22Flow','/out:'+str(exe),f,WORK/'B21SiteRules.cs',WORK/'B21CartesianPaths.cs'],cwd=TRACK,env=env,check=True)
        query=''.join(str(m)+' HHHHHCCSS dressed tight 0 4,-4,0,0,0,-2,-2,-1,1 0,0,0,0,0,2,-2,1,-1\n' for m in masks)
        p=subprocess.run([exe],input=query,env=env,cwd=TRACK,text=True,capture_output=True,check=True)
    out=[list(map(int,r.split())) for r in p.stdout.splitlines()]
    assert [r[0] for r in out]==masks
    counts=[sum(r[j] for r in out[1:])-8*out[0][j] for j in (1,2,3)]
    old=R('null-channels')['after_complete_local_operator_screen']
    assert all(0<=a<=b for a,b in zip(counts,old['total_scaleless']))
    # Zero-mark cubic endpoints are unchanged by the new test of internal Hessian paths.
    hcc=R('HCC-Cartesian-check')['original_two_axis_measured_HCC_masks'][-1]
    nulls=set(R('null-channels')['all_null_subset_masks'])
    extra=[m for m in hcc if (384|m) in nulls]
    assert all(m not in R('physical-HCC-cubic-pair')['active_paired_boson_masks'] for m in extra)
    common=list(old['intersection_with_explicitly_timed_families']);common[0]+=len(extra);common[2]=counts[2]
    more=[a-b for a,b in zip(counts,common)]
    assert min(more)>=0
    res=dict(all_null_word_counts=counts,intersection_with_final_explicit_sews=common,extra_null_words=more,HCC_null_masks=extra,
        one_vertex_and_nine_singletons=out,definition='Use the identical one-null-transfer inclusion/exclusion with exact coordinate physical paths. Every grouped word in this class has at most two Hessian marks and is already measured. Zero-mark physical and FP endpoint allowances are invariant under the strengthened physical path test.')
    print(record('component-null',res,verify),counts,more,flush=True);timing('component-null',dict(wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

