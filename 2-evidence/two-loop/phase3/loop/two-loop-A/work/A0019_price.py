"""Elementary lower measurements and A13 graph-price proxies for the null slice.

Prices include physical field, ordinary ghost loop and grouped word rates.
The rank ceilings select classical calibrated rows. No anomaly graph is run.
"""
from collections import Counter,defaultdict
import json
from time import perf_counter
from A0013_block_price import ROOT,load,key,expensive
from A0012_direct_probe_counts import read
from A0013_angular_transfer import controls


def main():
    controls();st=perf_counter()
    old=load('A0013-form-ward-counts')
    live=load('A0019-null-ward-counts')
    W=load('A0012-physical-spin11')['physical_Ward_action_by_valence']
    w={tuple(z[:3]):z[-1] for z in load('A0013-ward-blocks')['rows']}
    a={tuple(z[1:4]):z[-1] for z in old['rows'] if z[4]=='action'}
    anchors={tuple(map(int,k.split(','))) for k in load('A0013-target-species')['ninth_anchors']}
    u={tuple(z[:3]):z[3]+(z[4] if tuple(z[:3]) in anchors else 0) for z in live['rows']}
    rank={x:(u[x] if sum(x)==9 else a[x])-v for x,v in w.items()}
    groups=defaultdict(list);previous=defaultdict(list);early=[];rigid=[]
    for n,h,c,s,g,m in old['rows']:
        if not m or g=='action':continue
        t=(h,c,s);d=read(t,n,g,False)
        if n<3:early.append((m,d));continue
        x=(h+(g=='vector'),c,s+(g=='spin'))
        groups[x].append((m,d));previous[n+1].append(d)
    for n,h,c,s,g,m in load('A0012-lower-chart-dimensions')['rows']:
        if n!=9 or not m:continue
        z=(h,c,s)
        d=Counter(read(z,7,'spin',True))
        if c:
            # Form -> spin requires one local spin gauge compensation.
            more=read((h,c-1,s),7,'spin',False)
            for y,v in more.items():d[y]+=c*v
        rigid.append(d)
    # These additional tests see the eight-physical-wave rigid class.
    # They annihilate the pure ninth-order action diagonal.
    for h in range(9):
        for c in range(9-h):
            s=8-h-c
            if s%2:previous[9].append(read((h,c,s),7,'spin',True))
    u0=749
    extra={}
    for k in range(4,10):
        extra[k]=u0;u0+=W[k]
    assert u0==619536018148893
    support={}
    for tag,file in [('live','A0019-null-ward-counts'),('all_classical','A0019-null-classical'),('conditional_bosonic','A0019-null-bosonic')]:
        z=load(file);S=z.get('compressed_rows',z.get('combined_support'))
        support[tag]=dict(combined=S,extra_rigid_rows=u0,elementary=S+(9 if tag=='all_classical' else 8)*u0)
    raw=load('A0012-price');gr=load('A0012-grouped-price');poles=load('A0013-pole-price')['histogram']
    upper=load('A0012-direct-probe-counts')['upper_subleading_queries']
    rates={}
    direct={};polerank={};ordinary={};placement={}
    for h,c,s,f,explicit in load('A0013-pole-dimensions_ambient')['rows']:
        x=(h,c,s);k=sum(x);name=key(x)
        early_cost=sum(m*d.get(x,0) for m,d in early)
        ordinary_local=sum(expensive(rank[y],family,x) for y,family in groups.items())
        # Previous-arity directions may be realized at any of these types.
        # No availability claim for the new null-shell product chart is needed.
        add_LOCAL=sum(extra[j]*max([d.get(x,0) for d in ds]+[0]) for j,ds in previous.items())
        add_rigid=u0*max([d.get(x,0) for d in rigid]+[0])
        placement[name]=[early_cost,ordinary_local,add_LOCAL,add_rigid,upper.get(name,0)]
        direct[name]=sum(placement[name])
        ev=str(max(4,k+k%2))
        rates[name]=sum(i*j for i,j in zip(poles[name]['per_read_word_counts'],
                          raw['rates_by_even_bin'][ev]+[gr['grouped_rate'][ev]]))
        polerank[name]=poles[name]['priced_rank']
        ordinary[name]=polerank[name]+(f if k<5 and c else explicit)
    top=load('A0013-upper-prune')['total_upper_worker_seconds']
    models={}
    for label,ireads in [('ordinary',ordinary),('B9.3',polerank)]:
        for name,coef in [('given_duals',0),('one_prime',raw['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',raw['exact_rational_seconds_per_cubic_unit'])]:
            graph=top;interp=0;selected={};bysize=Counter();nwork=Counter()
            for x,v in direct.items():
                k=sum(map(int,x.split(',')));d=ireads[x]
                use=d*rates[x]+coef*d**3<v*rates[x]
                n=d if use else v
                method=label if use else 'direct'
                graph+=n*rates[x]
                if use:interp+=coef*d**3
                selected[x]=[method,n];bysize[k]+=n*rates[x];nwork[method]+=n
            models[label+','+name]=dict(graph_seconds=graph,interpolation_seconds=interp,
                sum_seconds=graph+interp,ninth_and_lower_by_grade=bysize,counts=nwork,choices=selected)
    nx=max(rank,key=rank.get)
    assert sum(rank[x] for x in rank if sum(x)==9)==116783298934579317
    print(json.dumps(dict(support=support,local_diagonal_rank_by_histogram={key(k):v for k,v in rank.items()},
        by_grade={k:dict(local_diagonal=sum(v for x,v in rank.items() if sum(x)==k),
            lower_extension=extra[k],physical=W[k]) for k in extra},rank_largest=list(nx),largest_local_rank=rank[nx],
        largest_dense_square_bytes=8*rank[nx]**2,placement_ceiling=placement,models=models,
        direct_only_graph_proxy=top+sum(direct[x]*rates[x] for x in direct),common_top=top,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
