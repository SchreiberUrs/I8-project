"""Per-row cost of the full higher-boost stationary trees, plus frontier candidates for exact Hessian screening."""
from collections import defaultdict
from functools import cache
from A0022_all_normal import merges
from B19_mergers import permitted
from B19_torus_trees import hard
import numpy as np
from time import perf_counter
from pathlib import Path
import json,sys
from A0022_price import price_phase,axes_key
from A0022_all_normal import B,canonical
from A0019_primitive_price import load
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
@cache
def allowed(sp,w):
    return bool(permitted(sp,np.array(w,dtype=int)))
@cache
def hard_ok(chart,i,j,sp):
    if j>=4:return True
    a,b=hard(chart,3)[1][i],hard(chart,3)[1][j]
    return allowed(sp,tuple(x+y for x,y in zip(a,b)))
def main():
    controls();st=perf_counter();base=load('A0021-price-pooled');keys=list(base['units']);g=load('A0012-grouped-price')['grouped_rate'];P=price_phase()
    B19=json.loads((B/'B19-final-price.json').read_bytes());fits={'angular':B19['models']['angular,supplied']['fitted'],'direct':{}}
    if 'all' in sys.argv:
        fits.update(one_prime=B19['models']['angular,one_prime']['fitted'],rational=B19['models']['angular,rational_proxy']['fitted'])
    norms={(k,tuple(w)):v for k,w,v in load('A0022-weight-trees-1')['normal_bare']};joint={}
    path=ROOT/'A0022-boost-material.json'
    if not path.exists():raise FileNotFoundError(path)
    if path.exists():
        for q in json.loads(path.read_bytes())['rows']:
            joint[q['chart'],q['hist'],tuple(map(tuple,q['weights']))]=q['orbits']
    mr={(k,tuple(v)):q for k,v,q in load('A0022-boost-one-merger')['rows']}
    allbest={};cases=[];grouped=defaultdict(list)
    for r,d in enumerate((3,3,2,2,1)):grouped[d].append(r)
    nval={k:sum(map(int,k.split(','))) for k in keys}
    for d,rs in grouped.items():
        doc=load('A0022-weight-trees-'+str(d))
        for r in rs:
            controls();phase=P[r]
            def unit(k,oc):
                n=nval[k];v=str(max(4,n+n%2));return oc[0]*phase[v]['physical']+oc[1]*phase[v]['FP']+oc[2]*g[v]
            rates={k:min(v['seconds'],unit(k,v['orbits'])) for k,v in base['units'].items()};by=defaultdict(list)
            coupons={(k,v):max(0.,rates[k]-unit(k,o)) for (k,v),o in mr.items()}
            for idx,(level,chart,w,ws,f) in enumerate(doc['rows']):
                k,x=canonical(w,[a[0] for a in ws]);p=unit(k,norms[k,x]);ju=joint.get((chart,k,tuple(map(tuple,ws))))
                if ju:p=min(p,unit(k,ju))
                bare=min(p,rates[k]);col={j:z*rates[j] for j,z in f.items()};assert f[k]==1;col[k]=bare
                if len(w)>=7:
                    for i,j,sp,ks,vs in merges(w,tuple(v[0] for v in ws)):
                        cp=coupons[ks,vs]
                        if cp and hard_ok(chart,i,j,sp) and allowed(sp,tuple(a+b for a,b in zip(ws[i],ws[j]))):col[ks]-=cp
                assert min(col.values())>-0.001
                for nm,fit in fits.items():
                    vals={s:x for s,x in col.items() if s not in fit};val=sum(vals.values());tag=level,chart,nm
                    by[tag].append((val,idx,k))
            for (lv,ch,nm),v in by.items():
                v.sort(reverse=True);val,i,k=v[0];key=f'{lv},{r+3},{nm}'
                current=allbest.get(key)
                if current is None or current['per_row']>val:
                    allbest[key]=dict(per_row=val,rank=r+3,boost=lv,chart=ch,outer=k,index=i,weights=doc['rows'][i][3])
                if nm=='angular':
                    cases.append([r+3,lv,ch,[[i,k,vv,doc['rows'][i][3]] for vv,i,k in v[:24]]])
    print(json.dumps(dict(best=allbest,candidates=cases,normal_histograms=len(norms),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
