"""Price disjoint compiled branches selected by whether particular original legs are singleton roots."""
from collections import Counter
from functools import cache
from itertools import combinations,product
from pathlib import Path
from time import perf_counter,process_time
import argparse,json,os,subprocess,time
from frozen_tree_prices import native,reference,phase_data,COST,ULTRA,read,single_core,child_cpu,check_stop
from hashlib import sha256

def build():
    old,env=native();folder=old.parent;src=folder/'AdaptiveFlow.cs';exe=folder/'AdaptiveFlow.exe'
    text=old.with_suffix('.cs').read_text();cut='        }\n    }\n    static bool Local('
    extra="""        }
        if(mustComposite!=0){
            var allowed=new List<int>[N];allowed[0]=new List<int>{0};
            for(int m=1;m<N;m++){
                var offer=new HashSet<int>();int bit=m&-m,rest=m^bit,sub=rest;
                while(true){
                    int block=sub|bit;
                    if((block&(block-1))!=0 || (block&mustComposite)==0)
                        foreach(int root in current[block])foreach(int tail in allowed[m^block])offer.Add(root+tail);
                    if(sub==0)break;sub=(sub-1)&rest;
                }
                allowed[m]=offer.ToList();
            }
            profiles=allowed;
        }
    }
    static bool Local("""
    assert text.count(cut)==1;text=text.replace(cut,extra)
    text=text.replace('noSingleton,frozen;','noSingleton,frozen,mustComposite;')
    oldparse='hm=mode.Length>2?int.Parse(mode[2]):0;'
    assert text.count(oldparse)==1;text=text.replace(oldparse,'hm=0;mustComposite=mode.Length>2?int.Parse(mode[2]):0;')
    if not exe.exists() or not src.exists() or src.read_text()!=text:
        src.write_text(text,'ascii');csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],env=env,cwd=folder,check=True,timeout=40)
    return exe,env,sha256(text.encode()).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('label');p.add_argument('ids',type=int,nargs='+');p.add_argument('--depth',type=int,default=3)
    p.add_argument('--cap',type=int,default=150);p.add_argument('--max-jobs',type=int,default=8000);z=p.parse_args()
    assert z.label.isalnum() and 1<=z.depth<=9 and 1<=z.cap<=550
    check_stop();single_core();tic=process_time();exe,env,digest=build();folder=exe.parent
    tab=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];sector=read(COST/'uniform-root-sector.json')['rows']
    lookup={}
    with (COST/'root-sector-pilot'/'rates.txt').open() as f:
        for line in f:
            t=line.split()
            if t[0]=='R':lookup[int(t[1])]=tuple(map(float,t[2:]))
    _,ph,groups=phase_data();units=[ph[r]['10'][['physical','FP'][j]] if j<2 else groups['10'] for r in range(4) for j in range(3)]
    file=folder/('adaptive-cache-'+digest[:14]+'.jsonl');stored={}
    if file.exists():
        for line in file.read_text().splitlines():
            idx,f,g,counts=json.loads(line);stored[idx,f,g]=counts
    rows=[];cpu=0.;started=0
    for idx in z.ids:
        check_stop();w,k,q,old,bare,compiled=tab[idx];word=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))))
        parts={}
        for j,t in enumerate(zip(word,q)):parts.setdefault(t,[]).append(j)
        sets=list(parts.values())
        @cache
        def canon(f,g):
            assert not f&g
            f0=g0=0
            for s in sets:
                a=sum((f>>i)&1 for i in s);b=sum((g>>i)&1 for i in s);f0+=sum(1<<i for i in s[:a]);g0+=sum(1<<i for i in s[a:a+b])
            return f0,g0
        states={(0,0),(511,0)}
        layer={(0,0)}
        for depth in range(z.depth):
            nxt=set()
            for f,g in layer:
                for i in range(9):
                    bit=1<<i
                    if (f|g)&bit:continue
                    nxt.update((canon(f|bit,g),canon(f,g|bit)))
            states.update(nxt);layer=nxt
        jobs=sorted((f,g) for f,g in states if (idx,f,g) not in stored)
        if started+len(jobs)>z.max_jobs:raise ValueError(('job cap',started,len(jobs)))
        if jobs:
            ip=folder/('adaptive-'+z.label+'.in');op=folder/('adaptive-'+z.label+'.out')
            ip.write_text(''.join(f"{j} {word} dressed_{f}_{g} tight 0 "+','.join(map(str,q))+'\n' for j,(f,g) in enumerate(jobs)),'ascii')
            with ip.open() as inf,op.open('w') as o:
                proc=subprocess.Popen([str(exe)],cwd=folder,env=env,stdin=inf,stdout=o,stderr=subprocess.STDOUT);tt=perf_counter()
                try:
                    while proc.poll() is None:
                        check_stop()
                        if cpu+child_cpu(proc)>z.cap or perf_counter()-tt>z.cap*2+15:raise TimeoutError('bounded branch count')
                        time.sleep(.2)
                finally:
                    if proc.poll() is None:proc.kill();proc.wait()
                cpu+=child_cpu(proc)
            if proc.returncode:raise ValueError(op.read_text().splitlines()[-6:])
            counted=op.read_text().splitlines();assert len(counted)==len(jobs);check_stop()
            with file.open('a',encoding='ascii') as o:
                for j,(key,line) in enumerate(zip(jobs,counted)):
                    h,*v=map(int,line.split());assert h==j and len(v)==3 and min(v)>=0
                    stored[idx,*key]=v;o.write(json.dumps([idx,*key,v],separators=(',',':'))+'\n')
            started+=len(jobs)
        assert stored[idx,0,0]==compiled and stored[idx,511,0]==bare
        bins=reference(word,q);pre={}
        for m,v in bins.items():
            c=[0.]*12
            for code,num in v.items():
                for j,k in enumerate(lookup[code]):c[j]+=num*k
            pre[m]=c
        @cache
        def sep(f,g):
            return tuple(sum(row[j] for k,row in pre.items() if (k&f)==f and not (k&g)) for j in range(12))
        assert all(abs(x-y)<=max(1.,abs(y))*1e-11 for x,y in zip(sep(0,0),sector[idx]['sector_expanded']))
        policy={};checks=0
        @cache
        def visit(f,g):
            nonlocal checks
            vals=[(x,-1) for x in sep(f,g)]
            c=stored[idx,f,g];vals=[min(t,(c[j%3]*units[j],-2)) for j,t in enumerate(vals)]
            if (f|g).bit_count()<z.depth:
                seen=set()
                for i in range(9):
                    bit=1<<i
                    if bit&(f|g):continue
                    a=canon(f|bit,g);b=canon(f,g|bit)
                    if (a,b) in seen:continue
                    seen.add((a,b));aa=visit(*a);bb=visit(*b)
                    assert all(abs(s+t-u)<=max(1.,abs(u))*1e-10 for s,t,u in zip(sep(*a),sep(*b),sep(f,g)))
                    checks+=1;vals=[min(v,(x+y,i)) for v,x,y in zip(vals,aa,bb)]
            policy[f,g]=vals
            return tuple(x for x,i in vals)
        best=visit(0,0);opt=[min(sector[idx]['separate'][r],sum(best[3*r:3*r+3])) for r in range(4)]
        def tree(f,g,j):
            val,choice=policy[f,g][j]
            if choice<0:return [f,g,choice,val]
            bit=1<<choice
            return [f,g,choice,val,tree(*canon(f|bit,g),j),tree(*canon(f,g|bit),j)]
        rows.append(dict(id=idx,word=word,charges=q,selected=opt,previous=sector[idx]['separate'],depth=z.depth,states=len(states),
                   partition_checks=checks,decisions=[tree(0,0,j) for j in range(12)]))
        print(idx,'states',len(states),'new',list(map(round,opt)),'native CPU',round(cpu,2),flush=True)
    check_stop();(COST/f'frozen-tree-{z.label}.json').write_text(json.dumps(dict(rows=rows,queries=started,native_cpu_s=cpu,
         python_cpu_s=process_time()-tic,executable_source_hash=digest,depth=z.depth),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
