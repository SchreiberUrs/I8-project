"""Componentwise common zeros of every independent two-neutral numerator at its own masses."""
from collections import Counter
from itertools import permutations
from time import process_time
import json
from higher_upper_paths import (COST,ULTRA,read,check_stop,H,C,Q,geometry,needed,
                              sources,apply,dw,interior,maxwell_density,dual)
from higher_upper_price import root_function

def common_linear_zero(v0,v1):
    if not v0 and not v1:return 'all'
    diff={k:v1.get(k,0)-v0.get(k,0) for k in v0.keys()|v1.keys()}
    k=next((k for k,c in diff.items() if c),None)
    if k is None:return None
    r=Q(-v0.get(k,0),diff[k])
    return r if all(v0.get(i,0)+r*x==0 for i,x in diff.items()) else None

def compute(ic,j,ax,leg):
    tic=process_time();cen,k,f,ns,q=geometry(ic,j,ax,leg);root=root_function(cen)
    maps=[sources(n) for n in ns]
    one=[tuple(apply(col,f) for col in z) for z in maps]
    profiles={};rawcounts=Counter();masschecks=set()
    for w in needed(cen,leg):
        if len(w)!=2:continue
        env=[None,None]
        for i,b in set(permutations(w)):
            seq=((i,),w);h,c=one[i]
            masspair=tuple(root(v) for v in seq)
            physical=tuple(r if j==0 else 1/r for r in masspair)
            for v,r in zip(seq,physical):
                if v in masschecks:continue
                pp=q(v,r)
                assert sum(x*pp[dual(t)] for t,x in enumerate(pp))==0
                pp=q(v,0)
                assert sum(x*pp[dual(t)] for t,x in enumerate(pp))!=0
                masschecks.add(v)
            den=Counter(masspair)
            z0,z1=[dw(q((i,),z),c) for z in (0,1)]
            density=maxwell_density(h,ns[b])
            paths=((0,apply(maps[b][0],z0),apply(maps[b][0],z1)),
                  (1,apply(maps[b][1],z0),apply(maps[b][1],z1)),
                  (1,interior(q(w,0),density),interior(q(w,1),density)))
            for s,v0,v1 in paths:
                r=common_linear_zero(v0,v1)
                if r=='all':
                    rawcounts['identically zero']+=1;continue
                d=dict(den)
                if r in physical:
                    x=masspair[physical.index(r)];d[x]-=1
                    if d[x]==0:del d[x]
                    rawcounts['one mass factor cancelled']+=1
                else:rawcounts['coprime to path masses']+=1
                if env[s] is None:env[s]={}
                for x,e in d.items():env[s][x]=max(env[s].get(x,0),e)
        profiles[','.join(map(str,w))]=[None if x is None else {str(k):v for k,v in x.items()} for x in env]
    return dict(profiles=profiles,path_counts=rawcounts,checked_masses=len(masschecks),cpu_s=process_time()-tic)

def main():
    import argparse
    p=argparse.ArgumentParser();p.add_argument('start',type=int);p.add_argument('end',type=int);o=p.parse_args()
    for ic in range(o.start,o.end+1):
        times=0;stats=Counter()
        for j in range(2):
            for ax in range(2):
                for leg in range(2):
                    check_stop();name=f'valued-upper-{ic}-{j}-{ax}-{leg}.json'
                    if (COST/name).exists():continue
                    r=compute(ic,j,ax,leg);check_stop()
                    (COST/name).write_text(json.dumps(r,separators=(',',':'))+'\n',encoding='ascii')
                    times+=r['cpu_s'];stats.update(r['path_counts'])
        print(ic,round(times,2),dict(stats),flush=True)
if __name__=='__main__':main()
