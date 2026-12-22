"""Constant row spaces of the two hard polarizations after zero, one or two attachments.
The two hard inputs use a common rational scale. Every ordered path is kept
separate. Pairs of slopes suffice for affine two-attachment numerators.
"""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement,permutations
from math import gcd,lcm
from time import process_time
import json
from joint_upper_currents import COST,ULTRA,read,check_stop,Q,hc,wedge,upper_pull,pad,RHO,scale,H,C
from higher_upper_paths import geometry,sources,apply,dw,interior,maxwell_density

def coordinates(a,b,state=None):
    if state==[2]:return state
    for m in a.keys()|b.keys():
        x=a.get(m,0);y=b.get(m,0)
        if not(x or y):continue
        r=gcd(x,y) or 1
        if (x or y)<0:r=-r
        line=[x//r,y//r]
        if state is None:state=line
        elif state!=line:return [2]
    return state

def encode(v):return [] if v is None else v

def main():
    tic=process_time()
    centers=read(ULTRA/'rank-three-axis-centers.json')['centers']
    hh=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];out={};stats=Counter()
    for ic,c in enumerate(centers):
        for j in range(2):
            for leg in range(2):
                check_stop();cen,kk,ignored,ns,mom=geometry(ic,j,0,leg)
                c0=[upper_pull({int(m):Q(x) for m,x in p[leg].items()},scale(-1,RHO[j])) for p in hh[j]]
                f0=[wedge(kk,x) for x in c0]
                den=lcm(*(x.denominator for a in c0+f0 for x in a.values()))
                c0=[{k:int(v*den) for k,v in a.items()} for a in c0]
                f0=[{k:int(v*den) for k,v in a.items()} for a in f0]
                maps=[sources(n) for n in ns];tag={};first=[]
                def reg(w,ls):
                    key=','.join(map(str,w));tag[key]=[encode(a) for a in ls]
                    for p,vec in enumerate(ls):stats[len(w),leg,p,0 if vec is None else 2 if len(vec)==1 else 1]+=1
                reg((),(None,coordinates(*c0)))
                for i,n in enumerate(ns):
                    batch=[[apply(col,f) for f in f0] for col in maps[i]]
                    first.append(batch);reg((i,),[coordinates(*a) for a in batch])
                for a,b in combinations_with_replacement(range(12),2):
                    w=a,b;lines=[None,None]
                    for i,k in set(permutations(w)):
                        h,c=first[i];density=[maxwell_density(v,ns[k]) for v in h]
                        for z in (0,1):
                            flux=[dw(mom((i,),z),v) for v in c]
                            for field,col in enumerate(maps[k]):
                                if lines[field]!=[2]:
                                    x,y=(apply(col,v) for v in flux)
                                    lines[field]=coordinates(x,y,lines[field])
                            if lines[1]!=[2]:
                                x,y=(interior(mom(w,z),v) for v in density)
                                lines[1]=coordinates(x,y,lines[1])
                    reg(w,lines)
                out[f'{ic},{j},{leg}']=tag
    rec=dict(branches=out,counts={str(k):v for k,v in stats.items()},cpu_s=process_time()-tic)
    check_stop();(COST/'hard-pair-image-ranks.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='ascii')
    print('ranks by n,leg,field,dimension',rec['counts'],'cpu',rec['cpu_s'])
if __name__=='__main__':main()
