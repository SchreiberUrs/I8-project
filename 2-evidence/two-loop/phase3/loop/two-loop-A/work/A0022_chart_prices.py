"""Charge-pattern prices for an ordinary or higher-weight stationary product, before taking the chart envelope."""
from collections import defaultdict
from functools import cache
from pathlib import Path
import json
import numpy as np
from A0022_price import price_phase,axes_key
from A0022_all_normal import B,canonical,merges
from A0022_boost_reprice import allowed,hard_ok
from B19_torus_price import archive
from B19_torus_trees import hard
from B19_mergers import permitted,separate
from A0019_primitive_price import load
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
@cache
def D(name):return load('A0022-'+name)
@cache
def params(rank):
    phases=price_phase()[rank-3];G=load('A0012-grouped-price')['grouped_rate'];U=load('A0021-price-pooled')['units'];keys=list(U)
    def unit(k,o):
        n=sum(map(int,k.split(',')));z=str(max(4,n+n%2));ph=phases[z];return o[0]*ph['physical']+o[1]*ph['FP']+o[2]*G[z]
    rates=np.array([min(u['seconds'],unit(k,u['orbits'])) for k,u in U.items()])
    return keys,unit,rates
@cache
def lookup(kind):
    if kind=='hard':
        tab={}
        for k,rows,counts in D('joint-first')['entries']:tab[k,tuple(map(tuple,rows))]=counts
        return tab
    if kind=='marginal' or kind=='compiled':
        rs=D('compiled-all')['rows']+D('compiled-extra')['rows'] if kind=='compiled' else D('all-normal-outer')['rows']+D('weight-trees-1')['normal_bare']
        return {(k,tuple(w)):v for k,w,v in rs}
    if kind=='coupons':return {(k,tuple(w)):v for k,w,v in D('all-normal-merge')['rows']+D('boost-one-merger')['rows']}
    if kind=='physical':
        out={}
        for stem in ('material-frontier','boost-material','condition-coverage'):
            for x in D(stem)['rows']:
                k=x['chart'],x['hist'],tuple(map(tuple,x['weights']));v=x['orbits'];out[k]=[min(a,b) for a,b in zip(out.get(k,v),v)]
        return out
    if kind=='fitted':return set(json.loads((B/'B19-delivery-price.json').read_bytes())['models']['supplied']['fitted'])
    if kind=='expanded_cap':return json.loads((B/'B19-delivery-price.json').read_bytes()),json.loads((B/'B19-dressed-price.json').read_bytes())['rank_details']
    raise ValueError(kind)
@cache
def rowspec(chart,dim,level):
    if level==2:
        f,outer,lab,keys=archive(chart,dim)
        return f,outer,lab,keys
    rows=[(w,q,count) for lv,ch,w,q,count in D('weight-trees-'+str(dim))['rows'] if lv==level and ch==chart]
    keys=list(params(3)[0]);pos={k:j for j,k in enumerate(keys)};f=np.zeros((len(rows),len(keys)),np.uint32)
    lab=np.zeros((len(rows),9,dim),np.int8);outer=np.empty(len(rows),np.intp)
    for i,(w,q,cs) in enumerate(rows):
        k=','.join(str(w.count(s)) for s in 'HCS');outer[i]=pos[k];lab[i,:len(w)]=q
        for a,b in cs.items():f[i,pos[a]]=b
    return f,outer,lab,keys
@cache
def prepare(chart,rank,level,front):
    controls();d=(3,3,2,2,1)[rank-3];f,outer,lab,ks=rowspec(chart,d,level);keys,unit,rate=params(rank);assert keys==ks
    pos={k:j for j,k in enumerate(keys)};hardq=np.array(hard(chart,3)[1]);fit=lookup('fitted')
    T=np.asarray(f.T,dtype=float,order='C')*rate[:,None];comp=np.empty(len(f));initial=D('joint-first')['entries']
    com=lookup('compiled');marg=lookup('marginal');mr=lookup('coupons');by=lookup('physical')
    jj=defaultdict(dict)
    for h,v,o in initial:
        s=''.join(k*l for k,l in zip('HCS',map(int,h.split(','))));jj[h][axes_key(s,v)]=o
    for j,k in enumerate(keys):
        ix=np.flatnonzero(outer==j)
        if not len(ix):continue
        w=separate(k,chart);n=len(w);a=lab[ix,:n,0]
        # Exact canonical normal profiles, with uniform rates for every polarization in that weight space.
        vals,inv=np.unique(a,axis=0,return_inverse=True);order=np.argsort(inv,kind='stable');edges=np.searchsorted(inv[order],range(len(vals)+1))
        for t,v in enumerate(vals):
            ids=ix[order[edges[t]:edges[t+1]]];ww=tuple(map(int,v));key=canonical(w,ww);z=unit(k,marg[key])
            T[j,ids]=np.minimum(T[j,ids],z);comp[ids]=unit(k,com[key])
            if n<7:continue
            for a,b,s,k0,v0 in merges(w,ww):
                if b<4 and not permitted(s,hardq[a]+hardq[b]):continue
                l=pos[k0];delta=max(0.,rate[l]-unit(k0,mr[k0,v0]))
                if delta:
                    take=permitted(s,lab[ids,a,:d]+lab[ids,b,:d]);T[l,ids[take]]-=delta
        if k in jj:
            for i in ix:
                z=jj[k].get(axes_key(w,lab[i,:n,:d]))
                if z:T[j,i]=min(T[j,i],unit(k,z))
    # The physical endpoint screens are already grouped by chart and external mask.
    fieldlens=np.array([sum(map(int,k.split(','))) for k in keys])
    candidate={h for ch,h,q in by if ch==chart and len(q[0])==d}
    targeted={};extra={}
    if front:
        for z in D(front)['rows']:
            if z['chart']==chart and z['level']==level and z['dim']==d:
                extra[z['hist'],tuple(map(tuple,z['weights']))]=z['orbits']
    if candidate or extra:
        for j,k in enumerate(keys):
            if k not in candidate and not any(h==k for h,q in extra):continue
            n=int(fieldlens[j])
            for i in np.flatnonzero(outer==j):
                ws=tuple(map(tuple,lab[i,:n,:d]));v=by.get((chart,k,ws))
                if v:T[j,i]=min(T[j,i],unit(k,v))
                cv=extra.get((k,ws))
                if cv:comp[i]=min(comp[i],unit(k,cv))
    assert T.min()>=-.001
    direct=T.sum(axis=0);ang=T[[k not in fit for k in keys]].sum(axis=0);del T
    charges,legs=lookup('expanded_cap')
    if level==2 and chart==legs[rank-3]['chart']:
        ang=np.minimum(ang,charges['models']['supplied']['whole_row_ceilings'][rank-3])
        direct=np.minimum(direct,charges['fully_direct']['whole_row_ceilings'][rank-3])
    return ang,direct,comp,outer,lab,keys

