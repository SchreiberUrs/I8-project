"""Price pure upper numerators on their selected rows and one polarization-blind denominator pool per center."""
from collections import Counter,defaultdict
from functools import cache
from time import process_time
import argparse,json
from new_center_tariffs import COST,ULTRA,read,check_stop,prices
from joint_upper_currents import A,H,C,Q,word_count,pencil,plus,choices

def options():
    raw=read(ULTRA/'clebsch-colored-word-index.json')
    I={tuple(map(int,k.split(','))):[{tuple(map(int,s.split(','))):c for s,c in d.items()} for d in seq] for k,seq in raw['indices'].items()}
    R=read(A/'A0021-price-pooled.json')['phases'];old=read(A/'A0012-price.json')['rates_by_even_bin'];g=read(A/'A0012-grouped-price.json')['grouped_rate']
    detail=read(A/'A0021-ranktwo-flow.json')['raw_upper_detail'];by=defaultdict(list);G={};P=defaultdict(set)
    for k,r in detail.items():
        h,a,b,s,t=k.split(',');a,b=int(a),int(b)
        if h!='0':continue
        n=8-a-b;e=n+2;bins=[e+3-row[0] for row in r['bins']];hh=int(s=='H')+int(t=='H')
        by[a,b].append((H if s=='H' else C,H if t=='H' else C,hh,bins));P[a,b].update(bins)
        for j in bins:
            geo=I[n,hh,j][-1]
            if (n,j) in G:assert G[n,j]==geo
            G[n,j]=geo
    @cache
    def numerators(a,b,m):
        n=sum(m);assert n==8-a-b;tag=str(max(4,n+2+(n+2)%2));result=[]
        for s,t,h,bins in by[a,b]:
            val=0.
            for j in bins:
                p,f,k=[word_count(ix,m) for ix in I[n,h,j][:3]]
                val+=min(p*R[tag]['physical']+f*R[tag]['FP'],p*old[tag][0]+f*old[tag][1])+k*g[tag]
            result.append((s,t,val,val))
        return result
    @cache
    def common(a,b,m):
        n=sum(m);t=str(max(4,n+2+(n+2)%2))
        return sum(word_count(G[n,j],m)*R[t]['common'] for j in P[a,b])
    return numerators,common

def pool(cen,geom):
    pat=tuple(read(ULTRA/'five-three-ordinary-exact.json')['pattern']);p=pencil(cen)
    total=Counter();groups=0;extra=0
    for x in choices(pat,4):
        rest=tuple(v-w for v,w in zip(pat,x));px=p(x)
        for y in choices(rest,2):
            a,b=sum(x),sum(y);m=tuple(sorted((v-w for v,w in zip(rest,y) if v>w),reverse=True))
            masses=plus(px,p(y));uni=len(masses)
            if all(v==1 for v in masses.values()):nodes=1+uni
            else:
                # The generic regular list may include the target zero. Simple subsets can also require cleared real-pole symbols.
                nodes=20+sum(masses.values())+uni;extra+=uni
            total[a+b]+=2*nodes*geom(a,b,m);groups+=1
    return dict(total=sum(total.values()),by_mergers=total,collapsed_assignments=groups,extra_real_node_reserve=extra)

def main():
    z=argparse.ArgumentParser();z.add_argument('--rule',default='multi-upper-dual-7-24-uniform');z=z.parse_args();tic=process_time()
    rule=read(COST/(z.rule+'.json'))['variants'][0];rows=defaultdict(list)
    centers={'old':read(ULTRA/'rank-three-axis-centers.json')['centers'],'new':read(COST/'extended-color-centers.json')['centers']}
    for r in rule['support']:
        k=r['origin'],r['ic'];rows[k].append(tuple(r['counts']))
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];get,common=options();results=[];total=0
    for (origin,i),cs in sorted(rows.items()):
        check_stop();cen=centers[origin][i];costs=prices(i,cen,get,hard,cs);assert all(r['common']==0 for r in costs)
        g=pool(cen,common);num=sum(r['graph'] for r in costs);total+=num+g['total']
        results.append(dict(origin=origin,center=i,rows=len(cs),numerators=num,geometry=g,
                            individual=[[r['counts'],r['graph']] for r in costs]))
        print(origin,i,len(cs),'numerator T',round(num/1e12,3),'geometry T',round(g['total']/1e12,3),flush=True)
    check_stop();out=dict(rule=z.rule,prior=rule['total'],prior_direct=rule['direct'],total=total,centers=results,
        numerator=sum(r['numerators'] for r in results),common=sum(r['geometry']['total'] for r in results),cpu_s=process_time()-tic)
    (COST/('pool-'+z.rule+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n','ascii');print('total',total,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
