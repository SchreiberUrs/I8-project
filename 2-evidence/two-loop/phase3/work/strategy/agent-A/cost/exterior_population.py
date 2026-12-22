"""Price the exterior support inventory in separately bounded, restartable one-core batches."""
from hashlib import sha256
from time import process_time,perf_counter
import argparse,json
from occupied_flow_prices import build,exterior,paired_count,collaps
from price_root_profiles import COST,ULTRA,read,encode,lines_for,persisted_counts,check_stop
from uniform_root_prices import pack,canonical,unpack
from bench_b21_join import single_core

def sources():
    rows=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];keys={};records=[]
    def store(k,v):
        if k in keys:assert keys[k]==v
        keys[k]=v
    for s,v in persisted_counts().items():store(pack(canonical(s)),v)
    for line in (COST/'uniform-extra-counts.jsonl').read_text().splitlines():
        s,v=json.loads(line);store(pack(canonical(s)),v)
    for i,(w,h,q,prev,b,c) in enumerate(rows):
        word=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))))
        store(pack(canonical(sorted(encode('HCS'.index(s),t,0) for s,t in zip(word,q)))),b)
        records.append((word,q,b,c))
    assert len(records)==17277 and len(keys)==66838
    return keys,records

def cachefile(folder,digest,kind):
    return folder/(('bare-' if kind=='bare' else 'compiled-pop-')+digest[:14]+'.jsonl')
def fetch(file):
    out={}
    if file.exists():
        for line in file.read_text().splitlines():
            k,v=json.loads(line)
            if k in out:assert out[k]==v
            out[k]=v
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument('kind',choices=['bare','compiled']);p.add_argument('label')
    p.add_argument('--quota',type=int,default=4000);p.add_argument('--cap',type=int,default=180)
    z=p.parse_args();assert z.label.isalnum() and 0<z.quota<=66838 and 5<=z.cap<=500
    check_stop();single_core();st=process_time();clock=perf_counter();old,_=build();exe,digest=exterior(old);folder=exe.parent
    raw,records=sources();file=cachefile(folder,digest,z.kind);known=fetch(file)
    def key(k):return (len(unpack(k)),k)
    order=sorted(raw,key=key) if z.kind=='bare' else list(range(len(records)))
    todo=[k for k in order if k not in known][:z.quota];cpu=0;done=0;improved=0
    for a in range(0,len(todo),96):
        check_stop();batch=todo[a:a+96]
        if z.kind=='bare':lines=lines_for([unpack(k) for k in batch]);baseline=[raw[k] for k in batch]
        else:
            lines=[f"{j} {records[i][0]} dressed_0 tight 0 "+','.join(map(str,records[i][1])) for j,i in enumerate(batch)]
            baseline=[records[i][3] for i in batch]
        vals,used=paired_count(exe,old,folder,'population-'+z.kind,lines,max(35,z.cap-cpu));cpu+=used
        literal=(folder/('standard-population-'+z.kind+'.out')).read_text().splitlines()
        assert len(literal)==len(baseline) and all(collaps(list(map(int,line.split()[1:])))==b for line,b in zip(literal,baseline))
        with file.open('a',encoding='ascii') as fp:
            for k,v,b in zip(batch,vals,baseline):
                assert len(v)==25 and all(0<=x<=y for x,y in zip(collaps(v),b)) and v[-1]==b[-1],(k,collaps(v),b)
                improved+=collaps(v)!=b
                fp.write(json.dumps([k,v],separators=(',',':'))+'\n')
        done+=len(batch)
        if cpu>=z.cap or perf_counter()-clock>z.cap*2+12:break
    total=len(known)+done
    rec=dict(kind=z.kind,total=total,expected=len(order),new=done,strictly_improved=improved,
             native_cpu_s=cpu,controller_cpu_s=process_time()-st,elapsed_s=perf_counter()-clock,source=digest)
    check_stop();(folder/('batch-'+z.kind+'-'+z.label+'.json')).write_text(json.dumps(rec)+'\n','ascii')
    print(rec,flush=True)
if __name__=='__main__':main()
