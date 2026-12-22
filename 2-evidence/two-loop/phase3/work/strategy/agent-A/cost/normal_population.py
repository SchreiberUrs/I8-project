"""Refresh the lower census using exact normal principal symbols, with per-cell controls and fallbacks."""
from time import process_time,perf_counter
from collections import Counter
from hashlib import sha256
import argparse,json
from price_root_profiles import COST,read,check_stop,lines_for
from occupied_flow_prices import run,paired_count,collaps
from ghost_extreme_flow import compileall
from exterior_population import sources,fetch,cachefile
from uniform_root_prices import unpack,canonical,pack
from bench_b21_join import single_core

def tables(kind):
    old,ext,ghost,cut,_=compileall()
    digest=lambda exe:sha256(exe.with_suffix('.cs').read_text().encode()).hexdigest()
    prior=fetch(cachefile(ext.parent,digest(ext),kind))
    if (COST/'normal-subprincipal.json').exists():
        previous=fetch(cachefile(ghost.parent,digest(ghost),kind));prior.update(previous)
        old,ext,ghost,cut,_=compileall(True)
    f=cachefile(ghost.parent,digest(ghost),kind)
    return old,ext,ghost,prior,f,fetch(f)

def merged(kind):
    _,_,_,p,f,q=tables(kind)
    sd={};source=None
    if (COST/'stationary-ghost-pilot/cut-winners.json').exists():
        from stationary_ghost_population import available
        _,sf,sd=available(kind);source=sf.name
        assert set(sd)<=set(q)
    return {**p,**q,**sd},dict(new=len(q),prior_kernel_only=len(set(p)-set(q)),overlapping=len(set(p)&set(q)),normal_cache=f.name,
        stationary_ghost_rows=len(sd),stationary_ghost_source=source)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['bare','compiled']);ap.add_argument('label')
    ap.add_argument('--cap',type=int,default=210);ap.add_argument('--quota',type=int,default=66838)
    ap.add_argument('--priority',choices=['coverage','exposure'],default='coverage');z=ap.parse_args()
    assert z.label.isalnum() and 3<=z.cap<=470;check_stop();single_core();st=process_time();ts=perf_counter()
    old,ext,ghost,prior,f,known=tables(z.kind);raw,db=sources();winners={4019,9937,13604,16448,4481,10377,4355,3230}
    if z.kind=='bare':
        orig=raw;exposure=Counter()
        for line in (COST/'root-all-pilot/exposure-census.txt').read_text().splitlines():
            k,n=map(int,line.split());exposure[pack(canonical(unpack(k)))]+=n
        def rank(k):return (-(exposure[k]*max(1,sum(raw[k][:2]))),len(unpack(k)),k)
        def lines(ids):return lines_for([unpack(k) for k in ids])
    else:
        orig={i:r[3] for i,r in enumerate(db)}
        def rank(k):return (k not in winners,-sum(orig[k][:2]),k)
        def lines(ids):return [f"{j} {db[i][0]} dressed_0 tight 0 "+','.join(map(str,db[i][1])) for j,i in enumerate(ids)]
    todo=sorted((k for k in orig if k not in known),key=lambda k:((k in prior) if z.priority=='coverage' else False,rank(k)))[:z.quota]
    cpu=0.;done=0;lower=0;added=0
    for a in range(0,len(todo),100):
        check_stop();batch=todo[a:a+100]
        for available in (False,True):
            group=[k for k in batch if (k in prior)==available]
            if not group:continue
            if available:
                vv,t=run(ghost,ghost.parent,'population-'+z.kind,lines(group),max(40,z.cap-cpu))
                for k,v in zip(group,vv):
                    for j in (1,13,24):v[j]=prior[k][j]
                    assert all(x<=y for x,y in zip(v,prior[k])),(k,v,prior[k])
                    lower+=v!=prior[k]
            else:
                vv,t=paired_count(ghost,old,ghost.parent,'population-'+z.kind,lines(group),max(40,z.cap-cpu))
                ref=(ghost.parent/('standard-population-'+z.kind+'.out')).read_text().splitlines()
                assert all(collaps(list(map(int,x.split()[1:])))==orig[k] for x,k in zip(ref,group))
                added+=len(group)
            cpu+=t
            with f.open('a',encoding='ascii') as out:
                for k,v in zip(group,vv):
                    assert all(x<=y for x,y in zip(collaps(v),orig[k])) and v[-1]==orig[k][-1]
                    out.write(json.dumps([k,v],separators=(',',':'))+'\n')
        done+=len(batch)
        if cpu>=z.cap or perf_counter()-ts>=2*z.cap+16:break
    rec=dict(kind=z.kind,new=done,strict_normal=len(known)+done,coverage=len(set(prior)|set(known))+added,
             expected=len(orig),additional_first_coverage=added,improved_over_prior_exterior=lower,
             native_cpu_s=cpu,python_cpu_s=process_time()-st,elapsed_s=perf_counter()-ts,source=f.name)
    check_stop();(ghost.parent/('batch-'+z.kind+'-'+z.label+'.json')).write_text(json.dumps(rec)+'\n','ascii');print(rec,flush=True)
if __name__=='__main__':main()
