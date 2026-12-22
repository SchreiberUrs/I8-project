"""Site-specific separate-symbol tariff using every solved stationary tree and the two actual torus charges."""
import argparse
from collections import Counter,defaultdict
from itertools import product
import os,subprocess
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,json,sha256
from B21_pair_solve import OUT as TREES
from B21_cartesian_check import read_chosen
from B21_mixed import CSC
from B19_scratch import scratch
from A0022_chart_prices import params

def read(st):return json.loads((WORK/('B21-'+st+'.json')).read_bytes())
def tree_types():
    site=read('site');saved=read('fermion-trees')['cases'];rr=read_chosen(TREES,[1]*256,{2*m for m in range(128)})
    out={}
    for r in site['currents']:
        m=r['mask'];out[m]=tuple(i for i,p in enumerate((r['metric'],r['three_form'])) if p)
    for leg,c in enumerate(saved):
        for x,z in c['currents'].items():out[(128<<leg)|int(x)]=(2,) if z else ()
    for m in range(128):
        if m.bit_count()>5:continue
        a=rr[2*m][1][0];out[384|m]=tuple(i for i,flag in enumerate((any(k<66 for k in a),any(k>=66 for k in a))) if flag)
    q=site['twice_charges'];weights={m:tuple(sum(q[j][i] for j in range(9) if m>>j&1) for i in (0,1)) for m in out}
    assert len(out)==501 and all(m.bit_count()<=7 for m in out)
    return out,weights

def blocks(mask):
    if not mask:yield ();return
    lo=mask&-mask;rem=mask^lo;s=rem
    while True:
        p=s|lo
        yield from ((p,)+r for r in blocks(rem^s))
        if not s:break
        s=(s-1)&rem

def main(verify):
    controls();tic=perf_counter();fields,ws=tree_types();unique=Counter();partitions=Counter();theoretical=0
    for ps in blocks(511):
        theoretical+=1
        if len(ps)<2 or any(not fields.get(m) for m in ps):continue
        partitions[len(ps)]+=1
        for assignment in product(*(fields[m] for m in ps)):
            row=tuple(sorted((f,*ws[m],int(m.bit_count()>1)) for f,m in zip(assignment,ps)))
            unique[row]+=1
    assert theoretical==21147 and partitions[9]==1
    table=sorted(unique,key=lambda z:(-len(z),z));queries=[]
    def query(label,sig,dim):
        word=''.join('HCS'[a] for a,x,y,off in sig);off=sum(t<<j for j,(a,x,y,t) in enumerate(sig))
        ww=[','.join(str(r[i]) for r in sig) for i in range(1,1+dim)]
        return ' '.join([str(label),word,'ward','tight',str(off),*ww])
    queries.append(query('original',table[0],1));queries.extend(query(i,r,2) for i,r in enumerate(table))
    t0=perf_counter()
    with scratch('check-native-') as tmp:
        env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp)};exe=tmp/'Separate.exe'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/out:'+str(exe),AW/'A0022Flow.cs'],env=env,cwd=TRACK,check=True)
        cmd=subprocess.run([exe],cwd=TRACK,env=env,input='\n'.join(queries)+'\n',text=True,capture_output=True,check=True)
    results=[(v.split()[0],list(map(int,v.split()[1:]))) for v in cmd.stdout.splitlines()]
    assert results[0]==('original',[1050719820,254365481,4663961]),results[0]
    assert len(results)==len(queries);keys,unit,rates=params(6);old=dict(zip(keys,rates));groups=defaultdict(lambda:[0,0,0,0,0.,0.]);out=[]
    for i,(sig,(label,n)) in enumerate(zip(table,results[1:])):
        assert i==int(label) and len(n)==3 and min(n)>=0
        h=','.join(str(sum(v[0]==k for v in sig)) for k in range(3));cnt=unique[sig];v=unit(h,n);small=min(float(old[h]),v)
        a=groups[len(sig)];a[0]+=cnt
        for j in range(3):a[1+j]+=cnt*n[j]
        a[4]+=cnt*v;a[5]+=cnt*small
        out.append(dict(root_signature=sig,multiplicity=cnt,physical_FP_grouped=n,one_symbol_unit_seconds=v,pooled_histogram_cap_seconds=float(old[h])))
    row_price=sum(v[4] for v in groups.values());capped=sum(v[5] for v in groups.values());end=perf_counter()
    original=json.loads((AW/'A0022-number-select.json').read_bytes())['results']['direct']
    cell=max(original['allocations'],key=lambda z:z['cell']);old_price=cell['maximum']['by_arity']['9'][3][4]
    core_clock=read('time-complete-subrow-benchmark')['wall_seconds']
    res=dict(physical_Torus_axes=[4,2],actual_complete_stationary_currents=len(fields),all_label_partitions=theoretical,
        usable_partitions_by_arity=dict(sorted(partitions.items())),nonzero_species_assigned_partitions=sum(unique.values()),distinct_bare_symbol_queries=len(table),
        counts_and_prices_by_arity=dict(sorted(groups.items())),aggregate_separate_event_inventories=[sum(v[1+j] for v in groups.values()) for j in range(3)],
        complete_site_specific_separate_tariff_seconds=row_price,with_archived_per_histogram_alternatives_seconds=capped,
        conservative_complete_tree_setup_seconds=core_clock,
        historic_selected_one_axis_separate_seconds=old_price,singleton_first_axis_replay=results[0][1],
        catalogue=out,original_A22_transfer_source=sha256((AW/'A0022Flow.cs').read_bytes()).hexdigest(),
        definition='Every unordered partition of the nine supplied external labels is enumerated. Each block may carry precisely the metric, three-form or gravitino actually present in its solved current; a vanishing current removes that placement. Each surviving species assignment is priced separately. Canonical grouping only reuses a count for charge-identical, same-species assignments with the same off-shell flags; multiplicity is restored. A22 ward-degree and two-axis charge tests apply. Its tight on-shell singleton rules are disabled on every incidence touching a composite off-shell tree. The nine-singleton first-axis count reproduces the original bare inventories. Timings assigned to surviving unmeasured physical, FP and grouped words are still archived tariffs, with the arity of the contracted symbol. The capped alternative also allows the archived generic per-histogram implementation. Timing the compiled sub-row does not time these different separate-symbol words.')
    print(record('site-separate-price',res,verify),'cases',len(table),'placements',sum(unique.values()),'new',row_price,'cap',capped,'old',old_price,flush=True)
    timing('site-separate-price',dict(enumeration_seconds=t0-tic,queries_and_pricing_seconds=end-t0,wall_seconds=end-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
