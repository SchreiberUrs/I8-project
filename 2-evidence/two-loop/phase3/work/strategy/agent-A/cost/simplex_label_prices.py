"""Use full S6 multiplicity blocks at one common Ward simplex to price complete O(5) label subspaces.

A raw or rooted grade at that simplex is equivariant on its flavour proxy.
All available rows there can certify different S6 types of the same shape.
"""
from ast import literal_eval
from collections import defaultdict
from functools import cache
from time import process_time
import json,argparse
from all_ward_menus import COST,ULTRA,BothMenus,read,costs,root_hists,check_stop
from ward_simplex_six_group import transforms,PERMS,cycles
from A0022_orthogonal import schur
from horizontal_grade_tests import sopair

def character(b,cy):
    h=[1]+[0]*16
    for k in cy:
        for j in range(k,17):h[j]+=h[j-k]
    std=[h[0]]+[h[j]-h[j-1] for j in range(1,17)]
    return schur(b,std,True,0)

def branch(beta):
    from collections import Counter
    import numpy as np
    types=transforms(65521);by=Counter(cycles(g) for g in PERMS)
    char={b:{cy:character(b,cy) for cy in by} for b in beta}
    out={}
    for t,mat in types.items():
        chars=mat.trace(axis1=1,axis2=2)%65521;chars=np.where(chars>32760,chars-65521,chars)
        val={cycles(g):int(k) for g,k in zip(PERMS,chars)}
        assert all(v==val[cycles(g)] for g,v in zip(PERMS,chars))
        for b in beta:
            q=sum(by[g]*val[g]*char[b][g] for g in by);assert q%720==0 and q>=0
            out[b,t]=q//720
    for b in beta:
        u,v=sopair(b);d=(2*u+3)*(2*v+1)*(u-v+1)*(u+v+2)//6
        assert sum(out[b,t]*types[t].shape[1] for t in types)==d
    return out,sorted(types)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--profile',default='seeded-ward-profiles');z=ap.parse_args()
    tic=process_time();m=BothMenus();nine,root=costs(m,read(COST/(z.profile+'.json'))['effective_prices'])
    meta=read(COST/'partial-shape-capacity.json')['rows'];labs={','.join(map(str,x['shape'])):x['labels'] for x in meta}
    beta=sorted({tuple(b) for labels in labs.values() for b,k,L in labels});B,types=branch(beta)
    costs_by={};used=0;checks=0;classlist=defaultdict(list)
    for w,h in root:classlist[w].append(h)
    def add(path,x,w,hs,table):
        nonlocal used,checks
        fees=[max(table[w,h][j] for h in hs) for j in range(5)];count=0
        for sh,row in x['results'].items():
            for label,v in row.get('blocks',{}).items():
                t=literal_eval(label)
                if t not in types:raise ValueError((path,label))
                if not isinstance(v,list) or len(v)!=3:raise ValueError((path,v))
                f,mul,rk=v
                assert sum(c*B[tuple(b),t] for b,c,L in labs[sh])==mul,(path,sh,label)
                checks+=1
                if not mul or rk!=mul:continue
                key=w,sh,t;count+=1
                if key not in costs_by:costs_by[key]=fees.copy()
                else:costs_by[key]=[min(a,b) for a,b in zip(costs_by[key],fees)]
        used+=int(count>0)
    for pat in ('ward-split-w*-r*-n*-p*.json','ward-histogram-*-w*-r*-n*-p*.json'):
        for f in sorted(ULTRA.glob(pat)):
            x=read(f);w=x['weight'];check_stop();add(f.name,x,w,root_hists(w,x,classlist[w]),root)
    for pat in ('mixed-grades-root-*.json','mixed-grades-nine6-*.json','six-orbit-nine-*.json'):
        for f in sorted(COST.glob(pat)):
            x=read(f);check_stop();add(f.name,x,x['w'],[tuple(h) for h in x['menu']],root if x.get('mode')=='root' else nine)
    rows=[]
    for x in meta:
        w=x['weight'];sh=','.join(map(str,x['shape']))
        for b,c,L in x['labels']:
            support=[t for t in types if B[tuple(b),t]]
            if all((w,sh,t) in costs_by for t in support):
                fees=[max(costs_by[w,sh,t][j] for t in support) for j in range(5)]
                rows.append(dict(w=w,shape=sh,b=b,rates=fees))
    result=dict(profile=z.profile,rows=rows,branch_checks=checks,contributing_catalogs=used,
                branch=[[b,[B[b,t] for t in types]] for b in beta],types=types,cpu_s=process_time()-tic)
    check_stop();(COST/('simplex-label-prices-'+z.profile+'.json')).write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print('full group blocks checked',checks,'catalogs used',used,'label prices',len(rows),'cpu',round(process_time()-tic,2),flush=True)
if __name__=='__main__':main()
