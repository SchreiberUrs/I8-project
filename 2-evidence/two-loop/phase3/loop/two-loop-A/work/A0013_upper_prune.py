"""Intersect species-resolved neutral-path identities with the rank-five
boost screen, signed ghost-pair matchings and the completed bare form bubble.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path
from time import perf_counter
import json
from A0012_top_boost_routes import DATS,SM,endpoint,mapping,apply,coeff,add,contains
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def load(z):return json.loads((ROOT/(z+'.json')).read_bytes())
N=(1,0,0);C=(0,1,0);U=(0,0,1);Z=(0,0,0)
def automaton(words):
    prefix={''}
    for w in words:prefix.update(w[:j] for j in range(1,len(w)))
    @cache
    def step(run,src,dst,neutral):
        if not neutral:return (dst if dst in prefix else '',0)
        if not run:run=src if src in prefix else ''
        p=run+dst
        if any(p.endswith(b) for b in words):return None
        pairs=int(p.endswith('www'))
        while p not in prefix:p=p[1:]
        return p,pairs
    return step
def inventory(tag,E,physical,step):
    budget=13-E;sl=2*(E-12);specs=('HCS',)*3 if physical else ('HCS','vw','vw')
    h=defaultdict(Counter)
    for d in DATS:
        if sum(d)>budget:continue
        for f in product(*specs):
            m=endpoint(f,d,tag,sl,False)
            if m:h[d,sum(d)][f,m,'',0]=1
    for ax in range(3):
        controls()
        for d in sorted(product(*(range(z+1) for z in SM)),key=sum):
            for used in range(budget+1):
                base=h.get((d,used))
                if not base:continue
                for u in DATS:
                    n=sum(u);dd=add(d,u);a=used+n-1
                    if not n or a>budget or not contains(dd):continue
                    out=h[dd,a];mul=coeff(d,u)
                    for (f,mask,run,pairs),v in base.items():
                        for b in specs[ax]:
                            entry=step(run,f[ax],b,u==N)
                            if entry is None:continue
                            m=apply(mask,mapping(f[ax],b,ax,u,tag,sl))
                            if m:
                                nr,j=entry;out[f[:ax]+(b,)+f[ax+1:],m,nr,pairs+j]+=v*mul
        new=defaultdict(Counter)
        for k,bag in h.items():
            for (f,m,_,j),v in bag.items():new[k][f,m,'',j]+=v
        h=new
    res=Counter()
    for (d,used),bag in h.items():
        u=tuple(a-b for a,b in zip(SM,d))
        if used+sum(u)!=budget:continue
        for (f,m,_,j),v in bag.items():
            if m&endpoint(f,u,tag,sl,True):res[j]+=v*coeff(d,u)
    return res
def bare(tag,e,step):
    sl=2*(e-12)
    @cache
    def paths(seq,a,b):
        if not seq:
            m=endpoint(('C',a,b),Z,tag,sl,False)
            return {('C',m,''):1} if m else {}
        out=Counter()
        for (s,m,run),v in paths(seq[:-1],a,b).items():
            for t in 'HC':
                w=step(run,s,t,seq[-1]==N)
                if w is None:continue
                mask=apply(m,mapping(s,t,0,seq[-1],tag,sl))
                if mask:out[t,mask,w[0]]+=v
        return dict(out)
    raw=Counter()
    for a,b in product(range(10),repeat=2):
        if a==b:continue
        seq=tuple(C if i==a else U if i==b else N for i in range(10))
        ins=[(seq,factorial(8))] if e==13 else [(seq[:i]+(add(seq[i],seq[i+1]),)+seq[i+2:],
             factorial(8)//(2 if seq[i]==seq[i+1] else 1)) for i in range(9) if seq[i]<=seq[i+1]]
        for word,mul in ins:
            for short in ('CC','HC','CH','SS','ww'):
                v,w=short;k=endpoint(('C',v,w),Z,tag,sl,True)
                raw[short]+=mul*sum(t for (s,z,run),t in paths(word,v,w).items() if s=='C' and z&k)
    paths.cache_clear()
    return [3*sum(v for k,v in raw.items() if k!='ww'),6*raw['ww']]
def main():
    controls();t=perf_counter();images=load('A0013-neutral-words');match=load('A0013-neutral-fp')['raw'];base=load('A0012-grouped-price')['screened_top']
    prev=load('A0013-fp-prune')['results'];prohibited=images['first_forbidden_boson_words']+['S'*(len(images['RS_image_ranks'])+1),'wwww']
    step=automaton(tuple(prohibited));bins={};price=0
    for tag,e in product('CH',(12,13)):
        controls();key=f'{tag},{e}';physical=inventory(tag,e,True,step);ghost=inventory(tag,e,False,step);subtract=bare(tag,e,step)
        assert set(physical)=={0}
        P=physical[0]-subtract[0];W=Counter({j:n*6 for j,n in ghost.items()});W[0]-=subtract[1];keep=0
        for j,N0 in W.items():
            a=match['live'].get(str(j),0);b=match['zero'].get(str(j),0);v=Q(N0*a,a+b)
            assert v.denominator==1;keep+=int(v)
        P0,F0=base[key]['retained'];F1=prev[key]['raw']['total']
        assert 0<=P<=P0 and 0<=keep<=F1
        pr,fr=base[key]['seconds'];seconds=P*pr/P0+keep*fr/F0;price+=seconds
        bins[key]=dict(physical=P,FP=keep,previous_physical=P0,previous_FP=F1,
            removal_relative_to_note4=[P0-P,F1-keep],bare_intersection=subtract,oriented_ghost_before_signed_weights=W,seconds=seconds)
        apply.cache_clear()
    print(json.dumps(dict(bins=bins,total_upper_worker_seconds=price,forbidden=prohibited,
        elapsed_seconds=perf_counter()-t,meaning='Runs restart at a nonneutral vertex or path endpoint. The intersection with the previously cancelled bare family is independently enumerated. Each surviving pair pattern is tested against the 231-fixture signed tensor.'),indent=2))
if __name__=='__main__':main()
