"""Spend bounded single-worker time on reusable bare graph orbits, retaining every completed count."""
from collections import defaultdict,Counter
from hashlib import sha256
from pathlib import Path
from time import process_time,perf_counter
import argparse,json,subprocess,time
from uniform_root_prices import unpack,canonical,pack,build,prepare
from price_root_profiles import A,COST,check_stop,lines_for,hist
from bench_b21_join import child_cpu,single_core

def main():
    z=argparse.ArgumentParser();z.add_argument('label');z.add_argument('--source',default='canon0')
    z.add_argument('--cap',type=float,default=80);z.add_argument('--count',type=int,default=2000)
    z.add_argument('--min-arity',type=int,default=2);z.add_argument('--max-arity',type=int,default=8)
    z.add_argument('--order',choices=('impact','coverage','length'),default='impact');z=z.parse_args()
    assert z.label.isalnum() and 0<z.cap<=600
    check_stop();single_core();tic=process_time();exe=build();data,base,known,tab=prepare(True)
    folder=exe.parent;src=folder/('exposure-'+z.source+'.txt');todo=[];summary=Counter()
    for line in src.read_text().splitlines():
        k,n=map(int,line.split());s=unpack(k);assert canonical(s)==s
        if k in known:continue
        a=len(s);summary[a]+=1
        if not z.min_arity<=a<=z.max_arity:continue
        unit=base[hist(s)];impact=n*(unit[0]+unit[1]+unit[2]+unit[3])
        score=(-impact if z.order=='impact' else -n if z.order=='coverage' else a,-n,a,k)
        todo.append((score,s,n))
    todo.sort();todo=todo[:z.count];jobs=[x[1] for x in todo]
    print('pending by arity',dict(summary),'selected',len(jobs),'CPU cap',z.cap,flush=True)
    if not jobs:return
    inputs=folder/('flow-'+z.label+'.in');output=folder/('flow-'+z.label+'.out')
    inputs.write_text('\n'.join(lines_for(jobs))+'\n','ascii')
    st=perf_counter();stopped=False
    with inputs.open('r',encoding='ascii') as inp,output.open('w',encoding='ascii') as o:
        proc=subprocess.Popen([str(A/'A0022Flow.exe')],cwd=COST,stdin=inp,stdout=o,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>=z.cap or perf_counter()-st>1.8*z.cap+15:
                    proc.kill();proc.wait();stopped=True;break
                time.sleep(.15)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        native=child_cpu(proc)
    if proc.returncode and not stopped:raise ValueError(output.read_text().splitlines()[-5:])
    lines=output.read_text().splitlines();complete=[]
    for j,line in enumerate(lines):
        t=line.split()
        if len(t)!=4:
            assert stopped and j==len(lines)-1;break
        i,*v=map(int,t);assert i==j and min(v)>=0;complete.append((jobs[j],v))
    if not stopped:assert len(complete)==len(jobs)
    check_stop();dst=COST/'uniform-extra-counts.jsonl'
    with dst.open('a',encoding='ascii') as f:
        for s,v in complete:f.write(json.dumps([s,v],separators=(',',':'))+'\n')
    rec=dict(label=z.label,requested=len(jobs),completed=len(complete),capped=stopped,native_cpu_s=native,py_cpu_s=process_time()-tic,
        by_arity=dict(Counter(len(s) for s,v in complete)),remaining_before=summary,source_sha256=sha256(src.read_bytes()).hexdigest())
    (COST/('uniform-flow-'+z.label+'.json')).write_text(json.dumps(rec,separators=(',',':'))+'\n','ascii')
    print('finished',len(complete),'CPU',round(native,2),'by arity',rec['by_arity'],'time cap reached',stopped,flush=True)
if __name__=='__main__':main()
