"""Obtain additional exact graph-word censuses for higher-weight whole stationary products."""
from pathlib import Path
from time import perf_counter
import json,sys
from A0022_material import evaluate
from A0022_all_normal import canonical,merges
from A0022_flow import batch
from A0019_primitive_price import load
from A0013_angular_transfer import controls
from B19_mergers import separate
def main():
    controls();st=perf_counter();mode=sys.argv[1];out=[]
    if mode=='bare':
        data=load('A0022-boost-price');jobs={};cases=[]
        for r,level,ch,cs in data['candidates']:
            for idx,k,score,weights in cs:
                sig=ch,k,tuple(map(tuple,weights))
                if sig in jobs:continue
                w=separate(k,ch);p=sum(1<<i for i,t in enumerate(w[:4]) if t=='C' and weights[i][0]>0)
                m=sum(1<<i for i,t in enumerate(w[:4]) if t=='C' and weights[i][0]<0)
                jobs[sig]=[ch,k,weights];cases.append((w,weights,p,m,0,'ward'))
        zs=evaluate(cases)
        for (ch,k,ws),z in zip(jobs.values(),zs):out.append(dict(chart=ch,hist=k,weights=ws,orbits=z))
    else:
        ref={(k,tuple(w)):v for k,w,v in load('A0022-all-normal-merge')['rows']};wanted=set()
        for lvl,ch,word,ws,tree in load('A0022-weight-trees-1')['rows']:
            if len(word)>=7:
                for i,j,s,k,vs in merges(word,tuple(x[0] for x in ws)):wanted.add((k,vs))
        missing=sorted(wanted-ref.keys())
        fresh=batch([(k,[v],'ward',False,0) for k,v in missing])
        ref.update(zip(missing,fresh));out=[[k,v,ref[k,v]] for k,v in sorted(wanted)]
    print(json.dumps(dict(mode=mode,unique=len(out),rows=out,seconds=perf_counter()-st),separators=(',',':')))
if __name__=='__main__':main()
