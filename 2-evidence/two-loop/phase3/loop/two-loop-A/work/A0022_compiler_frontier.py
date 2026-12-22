"""Joint complete compiled stationary symbols on the limiting charge patterns, with or without conditional spectator zeros."""
from time import perf_counter
import json,sys
from A0022_all_normal import B
from A0022_chart_prices import D
from A0022_condition_material import evaluate
from B19_mergers import separate
from A0013_angular_transfer import controls
def main():
    controls();st=perf_counter();source=sys.argv[1];candidates=D(source)['candidates'];jobs=[];seen=set()
    for d,w,ch,k,i,weights in candidates:
        key=d,w,ch,k,tuple(map(tuple,weights))
        if key not in seen:
            seen.add(key);name=separate(k,ch);p=sum(1<<i for i,s in enumerate(name[:4]) if s=='C' and weights[i][0]>0)
            m=sum(1<<i for i,s in enumerate(name[:4]) if s=='C' and weights[i][0]<0);jobs.append((d,w,ch,k,i,weights,name,p,m))
    old={};
    if len(sys.argv)>2:
        for q in D(sys.argv[2])['rows']:old[q['dim'],q['level'],q['chart'],q['hist'],tuple(map(tuple,q['weights']))]=q['orbits']
    out=[];cases=[];new=[]
    for j,(d,w,ch,k,i,ws,n,p,m) in enumerate(jobs):
        key=d,w,ch,k,tuple(map(tuple,ws))
        if key not in old:cases.append((n,ws,p,m,0,'dressed'));new.append(key)
    # Keep working-set growth bounded. The automaton is deterministic and controls are read between batches.
    for lo in range(0,len(cases),100):
        controls();old.update(zip(new[lo:lo+100],evaluate(cases[lo:lo+100]),strict=True))
    for (d,w,ch,k,i,ws,n,p,m) in jobs:
        v=old[d,w,ch,k,tuple(map(tuple,ws))];out.append(dict(dim=d,level=w,chart=ch,hist=k,index=i,weights=ws,orbits=v))
    if len(sys.argv)>2:
        known={(q['dim'],q['level'],q['chart'],q['hist'],tuple(map(tuple,q['weights']))) for q in out}
        out.extend(q for q in D(sys.argv[2])['rows'] if (q['dim'],q['level'],q['chart'],q['hist'],tuple(map(tuple,q['weights']))) not in known)
    print(json.dumps(dict(source=source,rows=out,fresh_cases=len(new),seconds=perf_counter()-st),separators=(',',':')))
if __name__=='__main__':main()
