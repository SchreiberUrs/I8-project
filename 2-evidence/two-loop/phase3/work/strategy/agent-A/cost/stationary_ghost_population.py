"""Reprice the lower raw population with the stationary de Donder ghost, retaining full predecessor counts per cell."""
from time import process_time,perf_counter
from collections import Counter
from hashlib import sha256
import argparse,json
from vector_ghost_counts import build_vector
from normal_population import tables
from occupied_flow_prices import run
from exterior_population import sources,fetch,cachefile
from uniform_root_prices import unpack,canonical,pack
from price_root_profiles import COST,check_stop,lines_for
from bench_b21_join import single_core

def available(kind):
    _,_,exe,_,digest=build_vector(True)
    path=cachefile(exe.parent,digest,kind)
    return exe,path,fetch(path)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['bare','compiled']);ap.add_argument('label')
    ap.add_argument('--cap',type=int,default=220);z=ap.parse_args()
    assert z.label.isalnum() and 5<=z.cap<=430;check_stop();single_core();st=process_time();wall=perf_counter()
    *_,old=tables(z.kind);exe,path,known=available(z.kind);raw,db=sources()
    exposure=Counter()
    if z.kind=='bare':
        for l in (COST/'root-all-pilot/exposure-census.txt').read_text().splitlines():
            k,n=map(int,l.split());exposure[pack(canonical(unpack(k)))]+=n
        def priority(k):return -(exposure[k]*max(1,sum(old[k][12:24])))
        def lines(xs):return lines_for([unpack(k) for k in xs])
    else:
        def priority(k):return -sum(old[k][12:24])
        def lines(xs):return [f"{j} {db[i][0]} dressed_0 tight 0 "+','.join(map(str,db[i][1])) for j,i in enumerate(xs)]
    todo=sorted(set(old)-set(known),key=lambda k:(priority(k),k));cpu=0.;done=changed=0
    for a in range(0,len(todo),100):
        check_stop();ks=todo[a:a+100];v,t=run(exe,exe.parent,'population-'+z.kind,lines(ks),max(30,z.cap-cpu));cpu+=t
        with path.open('a',encoding='ascii') as out:
            for k,x in zip(ks,v):
                y=old[k]
                for j in (1,13,24):x[j]=y[j]
                assert x[:12]==y[:12] and all(0<=i<=j for i,j in zip(x,y))
                changed+=int(x!=y);out.write(json.dumps([k,x],separators=(',',':'))+'\n')
        done+=len(ks)
        if cpu>=z.cap or perf_counter()-wall>=2*z.cap+20:break
    res=dict(kind=z.kind,recomputed=done,improved=changed,total_certified=len(known)+done,previous_population=len(old),native_cpu_s=cpu,
             python_cpu_s=process_time()-st,elapsed_s=perf_counter()-wall,source=path.name)
    check_stop();(exe.parent/f'batch-{z.kind}-{z.label}.json').write_text(json.dumps(res)+'\n','ascii');print(res,flush=True)
if __name__=='__main__':main()
