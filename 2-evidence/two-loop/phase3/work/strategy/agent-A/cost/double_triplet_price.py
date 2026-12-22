"""Price two independent physical triple images and three unrestricted ordinary slots."""
from collections import defaultdict,Counter
from itertools import combinations_with_replacement,product
from time import process_time,perf_counter
import json
from price_root_profiles import COST,ULTRA,check_stop,read
from refine_portfolio import BothMenus

def main():
    st=perf_counter();tic=process_time()
    m=BothMenus();vals,known=m.history();vals=m.conservative(vals,known)
    types=sorted(m.types);codes={t:1<<(4*j) for j,t in enumerate(types)}
    def code(v):return sum(codes[tuple(t)] for t in v)
    key={code(zip(word,q)):i for i,(word,q) in enumerate(zip(m.word,m.q))}
    image=read(ULTRA/'ward-triplet-image-65521.json')
    pools=defaultdict(list)
    for profile,d,wins in image['rows']:
        for t in wins:pools[d,t].append(code(profile))
    options={}
    for (p,keys),(q,cols) in combinations_with_replacement(sorted(pools.items()),2):
        options[p,q]=list({k+c for k in keys for c in cols})
    records=defaultdict(list);maxima={};counts=Counter()
    for n,soft in enumerate(combinations_with_replacement(types,3)):
        if n%32==0:check_stop()
        sc=code(soft);qs=sum(q for t,q in soft)
        for (p,q),opts in options.items():
            w=p[0]+q[0]-8-qs
            if w not in (4,8,12,16,20):continue
            w//=2
            ids=[key[sc+v] for v in opts]
            counts[w]+=1
            cheapest=[]
            for j in range(5):
                v,i=min((vals[i][j],i) for i in ids)
                cheapest.append(v)
                k=w,j+3
                if k not in maxima or v>maxima[k][0]:
                    maxima[k]=(v,i,soft,p,q)
            records[w].append([soft,p,q,cheapest])
    rows=[]
    for (w,r),(v,i,soft,p,q) in sorted(maxima.items()):
        old=m.family[w,r][0]
        rows.append(dict(w=w,r=r,previous=old,price=v,bottleneck=[i,soft,p,q],ratio=old/v))
        if r<7:print(w,r,round(v),round(old/v,4),flush=True)
    res=dict(rows=rows,requirements_by_weight=counts,checked_profiles=len(known),
             runtime_s=perf_counter()-st,cpu_s=process_time()-tic)
    (COST/'double-triplet-prices.json').write_text(json.dumps(res,indent=2)+'\n',encoding='ascii')
    (COST/'double-triplet-sector-prices.json').write_text(json.dumps(records,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
