"""Choose the next labelled stationary root separately in every resolved branch and every quantum occupancy cell."""
from collections import Counter
from functools import cache
from time import process_time
import argparse,json
import numpy as np
from marked_roots import Inventory,engines
from price_root_profiles import COST,ULTRA,check_stop,read,phase_data,decode
from uniform_root_prices import pack,canonical,unpack
from normal_population import merged
from occupied_flow_prices import run
from bench_b21_join import single_core

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',type=int,nargs='+');ap.add_argument('--depth',type=int,default=2)
    ap.add_argument('--fill',type=int,default=0);ap.add_argument('--cap',type=int,default=150);ap.add_argument('--stationary',action='store_true');z=ap.parse_args()
    assert z.label.isalnum() and 0<=z.depth<=4 and 0<=z.fill<=400 and 5<=z.cap<=400
    single_core();check_stop();st=process_time();folder,old,norm,digest=engines();f=folder/('symbols-'+digest[:14]+'.jsonl')
    cached={}
    for l in f.read_text().splitlines():key,v=json.loads(l);cached[tuple(map(tuple,key))]=v
    inherited=len(cached);stationary_keys=set()
    if z.stationary:
        folder,old,norm,digest=engines(True);f=folder/('symbols-'+digest[:14]+'.jsonl')
        if f.exists():
            for line in f.read_text().splitlines():
                key,v=json.loads(line);key=tuple(map(tuple,key));cached[key]=v;stationary_keys.add(key)
    compiled,_=merged('compiled')
    raw,stats=merged('bare');source=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];_,phase,g=phase_data()
    @cache
    def rates(n):
        s=str(max(4,n+n%2));return np.array([[phase[j][s]['physical']]*12+[phase[j][s]['FP']]*12+[g[s]] for j in range(4)])
    @cache
    def fees(key):return rates(len(unpack(key)))*np.asarray(raw[key])
    cpu=0.;rows=[]
    for i in z.ids:
        check_stop();_,h,qs,*_=source[i];w=''.join(k*n for k,n in zip('HCS',map(int,h.split(','))));inv=Inventory(w,qs)
        reps={};menus={};tree={};expanded={};shapes=Counter();seen=0
        def key(rem,fixed):
            return tuple(sorted([(x,1) for x in fixed]+[(b,0) for j,b in enumerate(inv.base) if rem>>j&1]))
        def ensure(rem,fixed):
            state=key(rem,fixed);reps.setdefault(state,(rem,fixed));return state
        initial=ensure(511,());cached[initial]=list(np.minimum(cached.get(initial,compiled[i]),compiled[i]))
        def collect(state,depth):
            nonlocal seen
            if (state,depth) in menus:return
            rem,fixed=reps[state];choices={}
            if depth and rem:
                visited=set()
                for j,b in enumerate(inv.base):
                    bit=1<<j
                    if not rem&bit or b in visited:continue
                    visited.add(b);others=rem^bit;s=others;ch=Counter()
                    while True:
                        u=s|bit
                        for k in inv.opts[u]:
                            v=ensure(rem^u,tuple(sorted(fixed+(k,))))
                            if len(v)>=2:ch[v]+=1
                        if s==0:break
                        s=(s-1)&others
                    if ch:
                        choices[b]=ch
                        for v in ch:collect(v,depth-1)
            menus[state,depth]=choices;seen+=1
            if seen%500==0:check_stop()
        collect(initial,z.depth)
        for state,(rem,fixed) in reps.items():
            exp=Counter()
            for x,n in inv.residual(rem).items():
                if len(x)+len(fixed)>=2:exp[pack(canonical(sorted(x+fixed)))]+=n
            tree[state]=exp
            assert all(k in raw for k in exp)
            expanded[state]=sum((n*fees(k) for k,n in exp.items()),np.zeros((4,25)))
        if z.fill and cpu<z.fill:
            missing=[s for s in reps if (s not in stationary_keys if z.stationary else s not in cached) and sum(tree[s].values())>1 and len(s)>=3]
            missing.sort(key=lambda s:(-expanded[s].max(),s))
            for start in range(0,len(missing),72):
                check_stop();ss=missing[start:start+72];lines=[]
                for j,k in enumerate(ss):
                    xs=[decode(x) for x,b in k];w0=''.join('HCS'[k0] for k0,q,off in xs)
                    frozen=sum(b<<v for v,(x,b) in enumerate(k));off=sum(b<<v for v,(k0,q,b) in enumerate(xs))
                    lines.append(f"{j} {w0} dressed_{frozen} tight {off} "+','.join(str(q) for k0,q,b in xs))
                vv,t=run(norm,folder,'adaptive',lines,45);oo,t2=run(old,folder,'adaptive-orig',lines,45);cpu+=t+t2
                with f.open('a',encoding='ascii') as fp:
                    for k,v,o in zip(ss,vv,oo):
                        for g0 in (1,13,24):v[g0]=o[g0]
                        assert all(x<=y for x,y in zip(v,o));cached[k]=v;stationary_keys.add(k)
                        fp.write(json.dumps([k,v],separators=(',',':'))+'\n')
                if cpu>=z.fill:break
        @cache
        def optimize(state,d):
            base=expanded[state].copy()
            if state in cached:base=np.minimum(base,rates(len(state))*np.array(cached[state]))
            wins=np.full((4,25),-1)
            for mark,children in menus[state,d].items():
                sub=sum((n*optimize(u,d-1)[0] for u,n in children.items()),np.zeros((4,25)))
                if d==z.depth:
                    cat=Counter()
                    for u,n in children.items():
                        for k,m in tree[u].items():cat[k]+=n*m
                    assert cat==tree[state]
                x=sub<base;wins=np.where(x,mark,wins);base=np.minimum(base,sub)
            shapes[d]+=int(np.any(wins>=0));return base,wins
        best,win=optimize(initial,z.depth)
        rows.append(dict(id=i,word=w,charges=qs,canonical_states=len(reps),states_with_cached_compilation=sum(s in cached for s in reps),
                labelled_placements=sum(tree[initial].values()),branch_advantage_states=dict(shapes),cells=best.tolist(),
                selected=best.sum(axis=1).tolist(),first_mark=win.tolist()))
        print(i,'states',len(reps),'native-priced',rows[-1]['states_with_cached_compilation'],'per-rank',
              list(map(round,best.sum(axis=1))),'controller',round(process_time()-st,2),'native',round(cpu,2),flush=True)
        check_stop();(folder/('prices-'+z.label+'.json')).write_text(json.dumps(dict(rows=rows,depth=z.depth,normal_input=stats,
            native_cpu_s=cpu,python_cpu_s=process_time()-st,source=digest,earlier_compiled_keys=inherited,stationary=z.stationary),separators=(',',':'))+'\n','ascii')
        optimize.cache_clear();inv.residual.cache_clear()
        if process_time()-st>=z.cap:break
if __name__=='__main__':main()
