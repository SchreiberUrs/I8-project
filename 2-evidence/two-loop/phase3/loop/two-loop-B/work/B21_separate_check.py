"""Independent square-free exponential census of the actual stationary roots and exact arithmetic on the reported decimal tariffs."""
import argparse
from collections import Counter
from fractions import Fraction as F
from B21_common import WORK,AW,controls,record,timing,perf_counter,json
from B21_separate_site import tree_types
from A0022_price import price_phase

def main(verify):
    controls();tic=perf_counter();fields,ws=tree_types();terms={}
    for m,types in fields.items():terms[m]=[(f,*ws[m],int(m.bit_count()>1)) for f in types]
    Z=[None]*512;Z[0]={():1}
    for m in range(1,512):
        if m%32==0:controls()
        width=m.bit_count();s=m;acc=Counter()
        while s:
            for t in terms.get(s,()):
                for tail,c in Z[m^s].items():acc[tuple(sorted((*tail,t)))]+=s.bit_count()*c
            s=(s-1)&m
        assert all(v%width==0 for v in acc.values());Z[m]={k:v//width for k,v in acc.items()}
    d=json.loads((WORK/'B21-site-separate-price.json').read_bytes())
    first={tuple(map(tuple,r['root_signature'])):r['multiplicity'] for r in d['catalogue']}
    assert Z[511]==first
    # Replay precisely the one-axis one-site stationary multiplicities used by A22.
    from B19_torus_trees import code
    from B19_scratch import scratch
    from B21_mixed import CSC
    import os,subprocess
    sig=next(k for k in first if len(k)==9);ww=[q[1] for q in sig]
    query='HHHHHCCSS 1 '+','.join(str(code((v,))) for v in ww)+' '+','.join(str(code((v,0,0))) for v in ww[:4])+'\n'
    with scratch('check-native-') as tmp:
        exe=tmp/'Parent.exe';env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp)}
        subprocess.run([CSC,'/nologo','/optimize+','/out:'+str(exe),AW/'A0022FermionTrees.cs'],cwd=WORK,env=env,check=True)
        text=subprocess.run([exe],cwd=WORK.parent,env=env,input=query,text=True,capture_output=True,check=True).stdout.split()
    hist={int(k):int(v) for k,v in (t.split('=') for t in text)};actual=Counter()
    for sig,n in first.items():actual[sum((100,10,1)[r[0]] for r in sig)]+=n
    assert all(n<=hist.get(k,0) for k,n in actual.items())
    phases=price_phase()[3];group=json.loads((AW/'A0012-grouped-price.json').read_bytes())['grouped_rate']
    cost=F();by=[];num=[0,0,0]
    for arity,entry in d['counts_and_prices_by_arity'].items():
        n=int(arity);lev=str(max(4,n+n%2));rates=[F(str(v)) for v in (phases[lev]['physical'],phases[lev]['FP'],group[lev])]
        counts=entry[1:4];part=sum(a*b for a,b in zip(counts,rates));cost+=part;by.append([n,counts,list(map(str,rates)),str(part)])
        assert abs(float(part)-entry[4])<1e-4
        num=[a+b for a,b in zip(num,counts)]
    assert num==d['aggregate_separate_event_inventories'] and abs(float(cost)-d['complete_site_specific_separate_tariff_seconds'])<1e-4
    res=dict(square_free_generating_function_coefficients=len(first),stationary_placements=sum(first.values()),
        A22_one_axis_root_placements=sum(hist.values()),actual_and_A22_placements_by_root_histogram={k:[actual[k],v] for k,v in sorted(hist.items())},all_symbol_orbits_by_type=num,exact_total_from_archived_decimal_rates=str(cost),independent_price_by_arity=sorted(by),
        definition='The identity E exp(T)=(E T)exp(T) counts the stationary partitions by their multisets of root species, both charges and off-shell flags. At each labelled subset, divide the weighted all-subset recurrence by its size and require exact divisibility of every multiset coefficient. This never fixes a first block or explicitly lists set partitions. The result agrees for every distinct bare-symbol signature. Independent aggregation by arity reconstructs the price from the three archived empirical rates, treating their displayed decimal values as rationals.')
    print(record('site-separate-check',res,verify),len(first),sum(first.values()),num,float(cost),flush=True)
    timing('site-separate-check',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
