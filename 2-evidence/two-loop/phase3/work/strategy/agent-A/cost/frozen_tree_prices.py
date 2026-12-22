"""Count a disjoint partial compilation with prescribed original labels outside every composite tree."""
from collections import Counter,defaultdict
from itertools import combinations,product
from pathlib import Path
from time import perf_counter,process_time
import argparse,json,os,subprocess,time
from price_root_profiles import A,COST,ULTRA,phase_data,read,encode,decode,hist,partitions,signatures,possible_types,parents,check_stop
from uniform_root_prices import pack,canonical,unpack
from bench_b21_join import single_core,child_cpu

def native():
    folder=COST/'frozen-tree-pilot';folder.mkdir(exist_ok=True);src=folder/'FrozenFlow.cs';exe=folder/'FrozenFlow.exe'
    code=(A/'A0022Flow.cs').read_text(encoding='utf-8-sig')
    def subst(old,new):
        nonlocal code
        assert code.count(old)==1;code=code.replace(old,new)
    subst('static int hp,hm,noSingleton;','static int hp,hm,noSingleton,frozen;')
    subst('if(pop[m]<=n-2)for','if((m&frozen)==0 && pop[m]<=n-2)for')
    subst('hp=mode.Length>1?int.Parse(mode[1]):0;', 'frozen=mode.Length>1?int.Parse(mode[1]):0;hp=0;')
    subst('new[]{"",".."}','new[]{"","..","../.."}')
    env=dict(os.environ,TEMP=str(folder),TMP=str(folder))
    if not exe.exists() or not src.exists() or src.read_text()!=code:
        src.write_text(code,'ascii');csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],cwd=folder,env=env,check=True,timeout=40)
    return exe,env

def reference(word,q):
    n=len(word);full=(1<<n)-1;species=[() for _ in range(full+1)];charge=[0]*(full+1)
    for m in range(1,full+1):
        bit=m&-m;i=bit.bit_length()-1;charge[m]=charge[m^bit]+q[i]
        if m==bit:species[m]=('HCS'.index(word[i]),);continue
        if m.bit_count()>n-2:continue
        allow=set(possible_types(charge[m]));hit=set()
        if allow:
            for part in partitions(m):
                if len(part)<2 or any(not species[b] for b in part):continue
                for f in product(*(species[b] for b in part)):hit.update(parents(f.count(0),f.count(1),f.count(2)))
                if allow<=hit:break
        species[m]=tuple(sorted(allow&hit))
    bins=defaultdict(Counter);total=Counter()
    for blocks in partitions(full):
        if len(blocks)<2 or any(not species[b] for b in blocks):continue
        sing=sum(b for b in blocks if b&(b-1)==0)
        choices=[[encode(f,charge[b],int(b&(b-1)!=0)) for f in species[b]] for b in blocks]
        for z in product(*choices):
            k=tuple(sorted(z));bins[sing][pack(canonical(k))]+=1;total[k]+=1
    assert total==signatures(word,tuple(q))
    return bins

def pattern(mask,word,q):
    return tuple(sorted((s,t) for i,(s,t) in enumerate(zip(word,q)) if mask>>i&1))

def main():
    z=argparse.ArgumentParser();z.add_argument('label');z.add_argument('ids',nargs='+',type=int)
    z.add_argument('--sizes',nargs='+',type=int,default=[1,2,3,4,5,6,7]);z.add_argument('--cap',type=int,default=120);z=z.parse_args()
    assert z.label.isalnum() and 1<=z.cap<=500
    check_stop();single_core();tic=process_time();exe,env=native();folder=exe.parent
    full=511
    data=read(ULTRA/'simplex-global-profile-price-02468.json')['rows']
    old=read(COST/'uniform-root-sector.json')['rows']
    lookup={};units,phase,group=phase_data()
    with (COST/'root-sector-pilot'/'rates.txt').open() as f:
        for line in f:
            t=line.split()
            if t[0]=='R':lookup[int(t[1])]=tuple(map(float,t[2:]))
    req=[];settings={}
    for i in z.ids:
        w,k,q,vals,bare,comp=data[i];word=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))))
        cases={pattern(mask,word,q):mask for mask in range(512) if mask.bit_count() in z.sizes}
        masks=sorted({0,511,*cases.values()});settings[i]=(w,word,q,masks,bare,comp)
        for m in masks:req.append((i,m,word,q))
    ip=folder/(z.label+'.in');outf=folder/(z.label+'.out')
    ip.write_text(''.join(f"{j} {word} dressed_{m} tight 0 "+','.join(map(str,q))+'\n' for j,(i,m,word,q) in enumerate(req)),'ascii')
    with ip.open() as inp,outf.open('w') as o:
        st=perf_counter();proc=subprocess.Popen([str(exe)],cwd=folder,stdin=inp,stdout=o,stderr=subprocess.STDOUT,env=env)
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>z.cap or perf_counter()-st>z.cap*2+15:raise TimeoutError('frozen census cap')
                time.sleep(.3)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(outf.read_text().splitlines()[-4:])
    rows=defaultdict(dict)
    for j,line in enumerate(outf.read_text().splitlines()):
        a,*cnt=map(int,line.split());assert a==j and len(cnt)==3 and min(cnt)>=0
        i,m,_,_=req[j];rows[i][m]=cnt
    result=[];tot=0
    for i,(w,word,q,masks,bare,comp) in settings.items():
        hits=rows[i];assert hits[0]==comp and hits[511]==bare and len(hits)==len(masks)
        bins=reference(word,q);separate={}
        for m,v in bins.items():
            calc=[0.]*12
            for k,c in v.items():
                for j,g in enumerate(lookup[k]):calc[j]+=c*g
            separate[m]=calc
        ref=old[i];original=ref['sector_expanded']
        assert all(abs(sum(row[j] for row in separate.values())-x)<max(abs(x)*1e-11,1e-4) for j,x in enumerate(original))
        # Each graph family may choose its own frozen subset independently.
        candidates=[];best=[(float('inf'),-1) for j in range(12)]
        for m in masks:
            cnt=hits[m]
            selected=[sum(row[j] for k,row in separate.items() if (k&m)==m) for j in range(12)]
            assert all(c<=v*(1+1e-11)+.001 for c,v in zip(selected,original))
            cprice=[cnt[j]*(phase[r]['10']['physical'] if j==0 else phase[r]['10']['FP'] if j==1 else group['10']) for r in range(4) for j in range(3)]
            offer=[max(0.,t-s)+cp for t,s,cp in zip(original,selected,cprice)]
            if m==0:assert all(abs(a-b)<max(1.,abs(b))*1e-11 for a,b in zip(offer,ref['sector_compiled']))
            for j,fee in enumerate(offer):best[j]=min(best[j],(fee,m))
            candidates.append(dict(mask=m,counts=cnt,offer=offer))
        for j,fee in enumerate(original):best[j]=min(best[j],(fee,-1))
        opt=[min(ref['separate'][r],sum(v for v,m in best[3*r:3*r+3])) for r in range(4)]
        print(i,'queries',len(masks),'old',list(map(round,ref['separate'])),'new',list(map(round,opt)),flush=True)
        result.append(dict(id=i,word=word,charges=q,masks=len(masks),selected=opt,previous=ref['separate'],winners=best))
        tot+=len(masks)
    check_stop();(COST/f'frozen-tree-{z.label}.json').write_text(json.dumps(dict(rows=result,queries=tot,native_cpu_s=cpu,
        python_cpu_s=process_time()-tic),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
