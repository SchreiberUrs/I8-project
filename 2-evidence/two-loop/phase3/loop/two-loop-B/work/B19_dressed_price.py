"""Price multi-current stationary partitions on the A22 frontier with full hard-subset charge flow."""
import argparse
from collections import Counter
from functools import cache
from itertools import product
from math import isclose
from time import perf_counter

from B18_flags import publish
from B18_replay import check_controls
from B19_frontier import archive,case,compile_native,fetch,from_chart,hard,key,local,parent,prepare,present,separate
from B19_form_trees import parts
from B19_price import a,b
from B19_scratch import scratch
from B19_torus_trees import weights


def from_text(text):
    w,mode,flag,off,d,hm,*axes=text.split();d=int(d);off=int(off);hm=int(hm)
    assert mode=='ward' and flag=='tight' and len(axes)==3
    cols=[list(map(int,t.split(','))) for t in axes]
    legs=[(s,tuple(q[i] for q in cols),bool(hm>>i&1),bool(off>>i&1)) for i,s in enumerate(w)]
    z=case(d,legs);assert present(z)==text
    return z


@cache
def rule(k,h,c,f):
    return parent(k+'H'*h+'C'*c+'S'*f)


def all_partitions(chart,d,k,labels,i):
    name=separate(k,chart);n=len(name);full=(1<<n)-1
    fixed=hard(chart,3)[1];w0=[fixed[j] if j<4 else tuple(x)+(0,)*(3-d) for j,x in enumerate(labels)]
    table=[()]*(full+1);profile=[()]*(full+1);marks={'H':100,'C':10,'S':1}
    hard_mask=15
    for m in range(1,full):
        bit=m&-m;j=bit.bit_length()-1;is_hard=not(m&~hard_mask)
        if m==bit:
            table[m]=((name[j],w0[j],is_hard,False),);profile[m]=(marks[name[j]],);continue
        # Enumerate just the attainable species histograms of the children.
        rest=m^bit;sub=(rest-1)&rest;types=set()
        while True:
            s=bit|sub;tail=m^s
            types.update(marks[t]+v for t,_,__,___ in table[s] for v in profile[tail])
            if not sub:break
            sub=(sub-1)&rest
        vv=tuple(sum(w0[j][l] for j in range(n) if m>>j&1) for l in range(3))
        a0=3 if is_hard else d
        if m.bit_count()<=n-2:
            z=tuple((t,vv,is_hard,True) for t in 'HCS' if vv[:a0] in weights(a0)[t]
                    and any(rule(t,v//100,v//10%10,v%10) for v in types))
            table[m]=z
            types.update(marks[t] for t,*_ in z)
        profile[m]=tuple(types)
    census=Counter();paths=Counter()
    # Cache the combined-leg tuple once per subset. Physical Wick contractions and
    # distinct labelled partitions are counted even when their charge certificates coincide.
    for partition in parts(full):
        m=len(partition)
        if m<2:continue
        for subset in product(*(table[j] for j in partition)):
            fields=key(''.join(t[0] for t in subset));census[fields]+=1
            if m<=n-2:paths[case(d,subset)]+=1
    f,outer,lab,ks=archive(chart,d)
    ref={ks[j]:int(v) for j,v in enumerate(f[i]) if v}
    assert ref==dict(census),(chart,d,k,i)
    return paths,census


def get_rates(r,rate):
    U=a('A0021-price-pooled')['units']
    return {k:min(v['seconds'],rate(r,k,v['orbits'])) for k,v in U.items()}


def compute():
    t=perf_counter();prior=b('B19-hard-frontier');ref,chosen,fit,rate,ranks,tail=prepare()
    known={from_text(s):q for s,q in prior['census']};seed=set(known)
    generic={r:get_rates(r,rate) for r in ranks};pool={};tested=Counter()
    def primary(r,x):
        old=x['start_columns'].copy();k=x['outer'];old[k]=min(old[k],rate(r,k,known[x['bare']]))
        for node,h,v in x['mergers']:
            if h not in fit and node in known:old[h]-=max(0.,v-rate(r,h,known[node]))
        return old
    group={}
    for r,rows in ranks.items():
        for x in rows:
            tag=r,x['index']
            group[tag]=primary(r,x)
    def assess(r,x):
        tag=r,x['index'];cols=group[tag].copy()
        paths=pool.get(tag,{})
        for node,(k,num) in paths.items():
            if node in known:
                cols[k]-=num*max(0.,generic[r][k]-rate(r,k,known[node]))
        return sum(v for k,v in cols.items() if k not in fit),cols
    passes=[]
    with scratch('check-hard-') as tmp:
        exe=compile_native(tmp)
        for width in (5,9,14,18):
            todo=[]
            for r,rows in ranks.items():
                old=max([tail[r]]+[assess(r,x)[0] for x in rows if (r,x['index']) in pool])
                eligible=[x for x in rows if (r,x['index']) not in pool and assess(r,x)[0]>old*(1+1e-13)]
                todo.extend((r,x) for x in sorted(eligible,key=lambda x:assess(r,x)[0],reverse=True)[:width])
            if not todo:break
            nodes=set();assign=0
            for r,x in todo:
                check_controls();chart=chosen[r]['chart'];d=(3,3,2,2,1)[r-3]
                paths,census=all_partitions(chart,d,x['outer'],x['weights'],x['index'])
                nz={}
                for node,num in paths.items():
                    k,_=local(node)
                    if k in fit:continue
                    # All non-fitted insertions with two or more mergers are priced.
                    nz[node]=k,num;nodes.add(node);assign+=num
                pool[r,x['index']]=nz;tested[r]+=sum(census.values())
            fresh=fetch(exe,nodes,known);passes.append([len(todo),fresh,assign])
            print('full-profile round',passes[-1],'cumulative wall',round(perf_counter()-t,2),flush=True)
    worst=[]
    for r,rows in sorted(ranks.items()):
        vals=[assess(r,x)[0] for x in rows];i=max(range(len(rows)),key=vals.__getitem__);x=rows[i];v,cols=assess(r,x)
        assert all(q>=-0.001 for q in cols.values()) and all(z<=x0['baseline']+.001 for z,x0 in zip(vals,rows))
        tail_cap=v<tail[r];j=max((k for k in cols if k not in fit),key=cols.get)
        worst.append(dict(rank=r,chart=chosen[r]['chart'],outer=x['outer'],index=x['index'],weights=x['weights'],
                          checked_frontier_peak=v,old_unlisted_upper=tail[r],whole_per_row=max(v,tail[r]),tail_controls=tail_cap,
                          selected_peak_bare=cols[x['outer']],selected_peak_biggest=j,selected_peak_biggest_value=cols[j],
                          full_stationary_inventories=sum((r,x0['index']) in pool for x0 in rows),
                          total_counted_classical_placements=tested[r]))
    bins=ref['weighted_rank_bins'];n=[0]*5
    for i,v in enumerate(bins):n[max(range(i+1),key=lambda j:worst[j]['whole_per_row'])]+=v
    for row,nn in zip(worst,n):row.update(rows=nn,selected_peak_cell=nn*row['selected_peak_biggest_value'])
    low=sum(q['whole_per_row']*q['rows'] for q in worst)
    total=low+prior['upper']+prior['tomography']+prior['shared_periods']
    assert total<prior['supplied_angular_graph_price']
    fresh=[(present(k),v) for k,v in sorted(known.items()) if k not in seed]
    # The earlier frontier receipt supplies the seed cases.
    return dict(graph_worker_seconds=total,lower=low,upper=prior['upper'],tomography=prior['tomography'],
                shared_periods=prior['shared_periods'],rank_budgets=bins,support=sum(bins),rank_details=worst,
                raw_input_counts_reconstructed=sum(tested.values()),passes=passes,
                unique_new_vertex_screens=len(fresh),census=fresh)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=compute();publish('B19-dressed-price.json',z,v.verify)
    print(z['graph_worker_seconds'],[(r['whole_per_row'],r['tail_controls']) for r in z['rank_details']])
