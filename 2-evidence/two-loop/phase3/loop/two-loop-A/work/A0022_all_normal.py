"""Complete normal-charge tariffs for all three hard quartets, including every one-merger type."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json,sys
from time import perf_counter
from A0013_angular_transfer import controls
from A0022_flow import batch,word
from A0012_tree_transport import root
from A0020_weighted_trees import W
from A0019_primitive_price import key,load
from functools import cache
WORK=Path(__file__).resolve().parent
B=WORK.parents[1]/'two-loop-B'/'work'
sys.path.append(str(B))
from B19_torus_price import archive
from B19_mergers import separate
def canonical(w,ws):
    return key(tuple(w.count(s) for s in 'HCS')),tuple(v for s in 'HCS' for v in sorted(a for a,b in zip(ws,w) if b==s))
@cache
def merges(w,ww):
    out=[]
    for i,j in combinations(range(len(w)),2):
        for sp,allowed in zip('HCS',W):
            s=ww[i]+ww[j]
            if s not in allowed or not root(w[i]+w[j]+sp):continue
            keep=[t for t in range(len(w)) if t not in (i,j)]
            k,vals=canonical(''.join(w[t] for t in keep)+sp,[ww[t] for t in keep]+[s])
            out.append((i,j,sp,k,vals))
    return out
def main():
    st=perf_counter();controls();kind=sys.argv[1]
    outset=set();counts=Counter();nd=0
    for chart in ('mixed','form','metric'):
        f,outer,lab,keys=archive(chart,1)
        for k0,labels in zip(outer,lab):
            k=keys[k0];w=separate(k,chart);v=tuple(map(int,labels[:len(w),0]))
            if kind=='outer':outset.add(canonical(w,v))
            if kind=='merge' and len(w)>=7:
                for x,y,sp,ks,vs in merges(w,v):outset.add((ks,vs));nd+=1
    cases=sorted(outset,key=lambda x:(len(x[1]),x))
    rs=batch([(k,[w],'ward',kind=='outer',0) for k,w in cases])
    for k,w in cases:counts[len(w)]+=1
    print(json.dumps(dict(mode=kind,unique_cases=len(cases),placements=nd,by_arity=counts,rows=[[k,w,r] for (k,w),r in zip(cases,rs)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

