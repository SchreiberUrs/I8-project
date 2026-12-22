"""Disjoint implementation prices indexed by occupied cubic hubs and quantum paths."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from time import perf_counter,process_time,sleep
import argparse,json,os,subprocess
import numpy as np
from frozen_tree_prices import reference,native
from price_root_profiles import A,COST,ULTRA,read,phase_data,hist,lines_for,persisted_counts,check_stop
from uniform_root_prices import unpack,pack,canonical
from bench_b21_join import single_core,child_cpu

def build():
    original,env=native()
    folder=COST/'occupied-flow-pilot';folder.mkdir(exist_ok=True)
    src=folder/'OccupiedFlow.cs';exe=folder/'OccupiedFlow.exe'
    base=original.with_suffix('.cs').read_text()
    a=base.index('    static long[] Calculate(');b=base.index('    static void Main()',a)
    code=base[:a]+(COST/'OccupiedFlow.csfrag').read_text()+base[b:]
    if not exe.exists() or not src.exists() or src.read_text()!=code:
        src.write_text(code,'ascii')
        compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],
            cwd=folder,env=dict(env,TEMP=str(folder),TMP=str(folder)),check=True,timeout=40)
    return exe,sha256(code.encode()).hexdigest()

def run(exe,folder,tag,lines,cap):
    inp=folder/(tag+'.in');out=folder/(tag+'.out')
    inp.write_text('\n'.join(lines)+'\n','ascii')
    with inp.open() as f,out.open('w') as o:
        proc=subprocess.Popen([str(exe)],cwd=folder,stdin=f,stdout=o,stderr=subprocess.STDOUT)
        start=perf_counter()
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>cap or perf_counter()-start>cap*2+20:raise TimeoutError((tag,cap))
                sleep(.25)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(out.read_text().splitlines()[-6:])
    rows=[]
    for j,line in enumerate(out.read_text().splitlines()):
        i,*v=map(int,line.split());assert i==j and len(v)==25 and min(v)>=0
        rows.append(v)
    assert len(rows)==len(lines)
    return rows,cpu


def exterior(exe):
    folder=COST/'exterior-flow-pilot';folder.mkdir(exist_ok=True)
    code=exe.with_suffix('.cs').read_text()
    a=code.index('    static bool Local(');b=code.index('    static string Key(',a)
    code=code[:a]+(COST/'ExteriorFlow.csfrag').read_text()+code[b:]
    def sub(before,after):
        nonlocal code
        assert code.count(before)==1,before
        code=code.replace(before,after)
    sub('Fits(q[m,0]+A[i][0]+B[j][0],q[m,1]+A[i][1]+B[j][1],q[m,2]+A[i][2]+B[j][2],d)',
        'VertexBudget(a,b,-1,m,A[i][0],B[j][0],0,d)')
    sub('Fits(q[m,0]+x[0]+y[0]+z[0],q[m,1]+x[1]+y[1]+z[1],q[m,2]+x[2]+y[2]+z[2],d)',
        'VertexBudget(a,b,c,m,x[0],y[0],z[0],d)')
    # Leave the one-occupied-path unmarked-hub cell to the unchanged grouped kernel.
    sub('p[1]-=18*bare;f[1]-=bare;','bare=0;')
    source=folder/'ExteriorFlow.cs';target=folder/'ExteriorFlow.exe'
    if not target.exists() or not source.exists() or source.read_text()!=code:
        source.write_text(code,'ascii');compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/out:'+str(target),str(source)],
            cwd=folder,env=dict(os.environ,TEMP=str(folder),TMP=str(folder)),check=True,timeout=40)
    return target,sha256(code.encode()).hexdigest()

def paired_count(exe,reference_exe,folder,tag,lines,cap):
    values,cpu=run(exe,folder,tag,lines,cap)
    if reference_exe is None:return values,cpu
    old,more=run(reference_exe,folder,'standard-'+tag,lines,max(.2,cap-cpu))
    for v,r in zip(values,old):
        for j in (1,13,24):v[j]=r[j]
        assert all(x<=y for x,y in zip(v,r)),(v,r)
    return values,cpu+more

def collaps(v):return [sum(v[:12]),sum(v[12:24]),v[24]]
def main():
    p=argparse.ArgumentParser();p.add_argument('label');p.add_argument('ids',type=int,nargs='+')
    p.add_argument('--cap',type=int,default=200);p.add_argument('--frozen',action='store_true');p.add_argument('--exterior',action='store_true');z=p.parse_args()
    assert z.label.isalnum() and 1<=z.cap<=540
    check_stop();single_core();tic=process_time();exe,digest=build();refexe=None
    if z.exterior:refexe=exe;exe,digest=exterior(exe)
    folder=exe.parent
    cached=folder/('bare-'+digest[:14]+'.jsonl');known={}
    if cached.exists():
        for line in cached.read_text().splitlines():
            key,v=json.loads(line);known[key]=v
    db=read(ULTRA/'simplex-global-profile-price-02468.json')['rows']
    reference_data=read(COST/'uniform-root-frozen.json')['rows']
    _,phase,group=phase_data();basis={};states={};terms={};truth={}
    for sig,c in persisted_counts().items():truth[pack(canonical(sig))]=c
    for line in (COST/'uniform-extra-counts.jsonl').read_text().splitlines():
        sig,c=json.loads(line);truth[pack(canonical(sig))]=c
    from price_root_profiles import encode
    for w,h,q,prev,b,c in db:
        word=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))))
        truth[pack(canonical(sorted(encode('HCS'.index(s),t,0) for s,t in zip(word,q))))]=b
    data={};jobs=[]
    for i in z.ids:
        w,h,q,prev,b,c=db[i];word=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))))
        bins=reference(word,q);terms[i]=bins
        if z.frozen:
            def key(m):return tuple(sorted((s,t) for j,(s,t) in enumerate(zip(word,q)) if (m>>j)&1))
            masks=sorted(set({key(m):m for m in range(512)}.values()))
        else:masks=[0,511]
        states[i]=masks;data[i]=word,q,b,c
        for m in masks:jobs.append((i,m))
    def valid(reduced,prior):return all(a<=b for a,b in zip(reduced,prior)) if z.exterior else reduced==prior
    keys=sorted({k for bins in terms.values() for counts in bins.values() for k in counts})
    todo=[k for k in keys if k not in known];cpu=0
    for j in range(0,len(todo),180):
        check_stop();batch=todo[j:j+180]
        vals,used=paired_count(exe,refexe,folder,'bare',lines_for([unpack(k) for k in batch]),max(.1,z.cap-cpu));cpu+=used
        with cached.open('a',encoding='ascii') as out:
            for k,v in zip(batch,vals):
                assert valid(collaps(v),truth[k]),(k,collaps(v),truth[k])
                known[k]=v;out.write(json.dumps([k,v],separators=(',',':'))+'\n')
    assert all(valid(collaps(known[k]),truth[k]) for k in keys)
    lines=[f"{j} {data[i][0]} dressed_{m} tight 0 "+','.join(map(str,data[i][1])) for j,(i,m) in enumerate(jobs)]
    compiled,used=paired_count(exe,refexe,folder,'compiled'+z.label,lines,max(.1,z.cap-cpu));cpu+=used
    counted=dict(zip(jobs,compiled));rows=[]
    def rates(n):
        u=str(max(4,n+n%2))
        return np.array([[phase[r][u]['physical']]*12+[phase[r][u]['FP']]*12+[group[u]] for r in range(4)])
    qrate={j:rates(j) for j in range(2,10)};prices={k:qrate[len(unpack(k))]*np.array(known[k]) for k in keys}
    for i in z.ids:
        word,q,b,c=data[i];assert valid(collaps(counted[i,0]),c) and valid(collaps(counted[i,511]),b)
        bins=terms[i];sep={m:sum((prices[k]*l for k,l in cnt.items()),np.zeros((4,25))) for m,cnt in bins.items()}
        total=sum(sep.values());best=total.copy();winners=np.full((4,25),-1);masks=states[i]
        for m in masks:
            original=sum((row for s,row in sep.items() if s&m==m),np.zeros((4,25)))
            alloc=qrate[9]*np.array(counted[i,m])+np.maximum(total-original,0)
            wins=alloc<best;winners=np.where(wins,m,winners);best=np.minimum(best,alloc)
        old=reference_data[i]['separate'];offer=best.sum(axis=1).tolist()
        choice=[min(x,y) for x,y in zip(offer,old)]
        rows.append(dict(id=i,word=word,charges=q,previous=old,selected=choice,cell_offer=offer,
                         masks=masks,winners=winners.tolist(),components=best.tolist(),full_compiled=counted[i,0],
                         bare=counted[i,511],expanded=total.tolist(),signature_count=len(set().union(*(set(x) for x in bins.values())))))
        print(i,'masks',len(masks),'previous',list(map(round,old)),'selected',list(map(round,choice)),flush=True)
    check_stop();(COST/(('exterior-flow-' if z.exterior else 'occupied-flow-')+z.label+'.json')).write_text(json.dumps(dict(rows=rows,native_cpu_s=cpu,
        python_cpu_s=process_time()-tic,compiled_queries=len(jobs),unseen_bare=len(todo),bare_checks=len(keys),source_sha256=digest),separators=(',',':'))+'\n','ascii')
    print('bare',len(keys),'new',len(todo),'compiled',len(jobs),'native CPU',round(cpu,2),'python CPU',round(process_time()-tic,2),flush=True)
if __name__=='__main__':main()
