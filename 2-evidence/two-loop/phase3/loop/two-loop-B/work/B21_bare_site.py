"""Independently price measured original-singleton Hessians inside the separate-symbol schedule."""
import argparse,gzip,os,subprocess
from collections import defaultdict
from fractions import Fraction as F
from B21_common import WORK,AW,TRACK,controls,record,timing,perf_counter,json
from B21_graded_inventory import replace_once
from B21_compiled_site import RULES
from B21_mixed import CSC
from B19_scratch import scratch
from A0022_price import price_phase

def get(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())
def source():
    src=(AW/'A0022Flow.cs').read_text(encoding='utf-8-sig')
    src=replace_once(src,'if(dressed)Profiles();','B21BareRules.Setup(word,off,q);if(dressed)Profiles();')
    old='if(!dressed)return Profile(a,b,c,m,ext[m,0],ext[m,1],ext[m,2],true,out d);'
    new='if(!dressed){bool yes=Profile(a,b,c,m,ext[m,0],ext[m,1],ext[m,2],true,out d);d=Math.Min(d,B21BareRules.Ceiling(a,b,c,m));return yes && d>=0;}'
    src=replace_once(src,old,new)
    src=replace_once(src,'string key=Key(a,b,-1,m,d)+":"+sg;','string key=Key(a,b,-1,m,d)+":"+sg+":"+B21BareRules.Cache(m);')
    return replace_once(src,' && (sg==0||support.Contains',' && B21BareRules.Possible(a,b,m,A[i],B[j],q[m,0]+A[i][0]+B[j][0],q[m,1]+A[i][1]+B[j][1]) && (sg==0||support.Contains')

def main(verify):
    controls();tic=perf_counter();old=get('site-separate-price');catalog=old['catalogue']
    prev=get('site-separate-check');same=sum(z['multiplicity'] for z in catalog);assert same==prev['stationary_placements']
    queries=[]
    def query(i,rows):
        w=''.join('HCS'[r[0]] for r in rows);off=sum(r[3]<<k for k,r in enumerate(rows))
        return ' '.join([str(i),w,'ward','tight',str(off),*(','.join(str(r[j]) for r in rows) for j in (1,2))])
    for i,row in enumerate(catalog):
        sig=row['root_signature'];queries.extend([query(i,sig),query(i,reversed_list(sig))])
    with scratch('check-native-') as tmp:
        f=tmp/'Flow.cs';f.write_text(source(),encoding='utf8');data=tmp/'rules.txt';data.write_bytes(gzip.decompress(RULES.read_bytes()))
        exe=tmp/'Bare.exe';env={**os.environ,'B21_SITE_FILTER':str(data),'B21_ROOT_ONLY':'0','B21_POLY_ONLY':'0','TEMP':str(tmp),'TMP':str(tmp)}
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/main:A22Flow','/out:'+str(exe),f,WORK/'B21BareRules.cs',WORK/'B21SiteRules.cs'],env=env,cwd=TRACK,check=True)
        p=subprocess.run([exe],input='\n'.join(queries)+'\n',env=env,cwd=TRACK,text=True,capture_output=True,check=True)
    vals=[list(map(int,x.split())) for x in p.stdout.splitlines()];ph=price_phase()[3]
    grp=json.loads((AW/'A0012-grouped-price.json').read_bytes())['grouped_rate'];assert len(vals)==2*len(catalog)
    by=defaultdict(lambda:[0,0,0,0]);rows=[];cost=F();changed=0
    for i,(entry,v,r) in enumerate(zip(catalog,vals[::2],vals[1::2],strict=True)):
        assert v==r and v[0]==i;counts=v[1:];orig=entry['physical_FP_grouped'];assert all(0<=a<=b for a,b in zip(counts,orig))
        n=len(entry['root_signature']);mult=entry['multiplicity'];lev=str(max(4,n+n%2))
        rates=[F(str(z)) for z in (ph[lev]['physical'],ph[lev]['FP'],grp[lev])];annual=sum(a*b for a,b in zip(rates,counts))
        by[n][0]+=mult
        for j,z in enumerate(counts):by[n][j+1]+=mult*z
        cost+=mult*annual;changed+=counts!=orig;rows.append([i,mult,counts,str(annual)])
    assert cost<F(prev['exact_total_from_archived_decimal_rates']) and sum(x[0] for x in by.values())==same
    res=dict(stationary_root_placements=same,unique_symbol_signatures=len(catalog),permuted_order_recomputations=len(catalog),changed_signatures=changed,
        total_by_arity=dict(sorted(by.items())),aggregate_orbits_by_type=[sum(v[j] for v in by.values()) for j in (1,2,3)],
        nine_singleton_inventory=by[9][1:],exact_total_from_archived_decimal_rates=str(cost),catalogue_indexed_by_original_signature=rows,
        definition='Within each bare symbol, apply measured field-incidence and momentum support only at a quantum vertex carrying one of the original nine particles alone. At that vertex there is no nontrivial stationary partition, so the dressed and bare operators coincide. Composite off-shell roots and every other local input retain A22 bounds. Indistinguishable signatures of the three neutral gravitons use the union of their actual supports. The labels are independently reversed in a second computation for each bare symbol. Multiplicities and arity-dependent transferred rates are kept exactly.')
    print(record('bare-site-measured-support',res,verify),changed,by[9],float(cost),flush=True);timing('bare-site-measured-support',dict(wall_seconds=perf_counter()-tic),verify)

def reversed_list(sig):return list(reversed(sig))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

