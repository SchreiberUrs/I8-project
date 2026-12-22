"""Price every tree placement even for high fermion count, retaining generic costs on uncatalogued bare signatures."""
from collections import Counter
from pathlib import Path
from time import perf_counter,process_time
import argparse,json,os,subprocess,time
from price_root_profiles import (COST,A,ULTRA,read,check_stop,phase_data,encode,decode,
                                persisted_counts,signatures,hist)
from bench_b21_join import single_core,child_cpu

def pack(s):return sum((int(e)+1)<<(7*i) for i,e in enumerate(sorted(s)))
def canonical(s):return tuple((v&~1) if v>=32 else v for v in s)
def unpack(n):
    a=[]
    while n:a.append((n&127)-1);n>>=7
    return tuple(a)
def count_code(k):
    h,c,s=map(int,k.split(','));return 100*h+10*c+s
def build():
    folder=COST/'root-all-pilot';folder.mkdir(exist_ok=True);exe=folder/'UniformRoots.exe'
    src=folder/'UniformRoots.cs';ref=A/'A0022FermionTrees.cs';frag=COST/'UniformRootPrices.csfrag'
    if exe.exists() and exe.stat().st_mtime>=max(ref.stat().st_mtime,frag.stat().st_mtime):return exe
    text=ref.read_text(encoding='utf-8-sig')
    # The second hard-weight screen assumes prescribed transverse directions for the first four slots.
    # The current experiment purchases arbitrary physical single-normal fields on all nine slots.
    a=text.index('            if(b<16){');b=text.index('            if(only==0)',a)
    text=text[:a]+text[b:]
    a=text.index('        foreach(int[] row in partitions[full])');b=text.index('    static void Main()',a)
    text=text[:a]+'        Measure(word,int.Parse(fields[4]),fields.Length>5);\n    }\n'+frag.read_text()+'\n'+text[b:]
    text=text.replace('static void Main(){','static void Main(string[] args){\n        LoadPrices(args[0]); if(args.Length>1 && args[1]!=\"-\")ExposurePath=args[1]; CanonicalFees=args.Length>2;')
    text=text.replace('Process(s.Split(\' \'));}', 'Process(s.Split(\' \'));} SaveExposure();')
    src.write_text(text,'ascii');env=dict(os.environ,TEMP=str(folder),TMP=str(folder))
    csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],
                   cwd=COST,env=env,timeout=30,check=True);return exe

def prepare(canon=False):
    units,phs,grouped=phase_data();phase=phs[:4]
    def unit(k,counts):
        n=sum(map(int,k.split(',')));v=str(max(4,n+n%2))
        return [counts[0]*ph[v]['physical']+counts[1]*ph[v]['FP']+counts[2]*grouped[v] for ph in phase]
    base={k:[min(x['seconds'],v) for v in unit(k,x['orbits'])] for k,x in units.items()}
    records=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];data=[]
    for w,k,q,old,b,c in records:
        h,cf,s=map(int,k.split(','));word='H'*h+'C'*cf+'S'*s
        sig=tuple(sorted(encode('HCS'.index(f),charge,0) for f,charge in zip(word,q)))
        data.append((word,q,sig,b))
    known=persisted_counts().copy()
    for word,q,sig,b in data:
        if sig in known:assert known[sig]==b
        known[sig]=b
    extra=COST/'uniform-extra-counts.jsonl'
    if extra.exists():
        for line in extra.read_text().splitlines():
            s,v=json.loads(line);s=tuple(s)
            if s in known:assert known[s]==v
            known[s]=v
    if canon:
        reduced={}
        for k,v in known.items():
            sig=canonical(k)
            if sig in reduced:assert reduced[sig]==v,(k,v,reduced[sig])
            reduced[sig]=v
        known=reduced
    fees={pack(s):[min(x,y) for x,y in zip(base[hist(s)],unit(hist(s),v))] for s,v in known.items()}
    assert len(fees)==len(known) and all(unpack(pack(s))==s for s in known)
    path=COST/'root-all-pilot'/'rates.txt'
    with path.open('w',encoding='ascii') as out:
        for k,v in base.items():out.write('H '+str(count_code(k))+' '+' '.join(map(repr,v))+'\n')
        for k,v in fees.items():out.write('R '+str(k)+' '+' '.join(map(repr,v))+'\n')
    return data,base,fees,path

def main():
    p=argparse.ArgumentParser();p.add_argument('label');p.add_argument('--start',type=int,default=0);p.add_argument('--count',type=int,default=40)
    p.add_argument('--ids',type=int,nargs='*');p.add_argument('--detail',action='store_true');p.add_argument('--controls',type=int,default=0)
    p.add_argument('--aggregate',action='store_true');p.add_argument('--select');p.add_argument('--canon',action='store_true')
    p.add_argument('--cap',type=int,default=240);opt=p.parse_args();assert opt.label.isalnum() and 0<opt.cap<=600
    check_stop();single_core();exe=build();data,base,fees,tariffs=prepare(opt.canon)
    fk=lambda s:pack(canonical(s) if opt.canon else s)
    ids=opt.ids if opt.ids else read(COST/(opt.select+'.json'))['ids'] if opt.select else list(range(opt.start,min(opt.start+opt.count,len(data))))
    d=COST/'root-all-pilot';ip=d/'cases.txt';log=d/('run-'+opt.label+'.txt')
    with ip.open('w',encoding='ascii') as f:
        for i in ids:
            word,q,_,_=data[i];qs=','.join(str(444+x) for x in q)
            f.write(word+' 1 '+qs+' '+','.join(str(444+x) for x in q[:4])+' '+str(i)+(' details' if opt.detail else '')+'\n')
    st=perf_counter()
    with ip.open('r',encoding='ascii') as inp,log.open('w',encoding='ascii') as f:
        args=[str(exe),str(tariffs),str(d/('exposure-'+opt.label+'.txt')) if opt.aggregate else '-']+(['canon'] if opt.canon else [])
        proc=subprocess.Popen(args,cwd=COST,stdin=inp,stdout=f,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>opt.cap or perf_counter()-st>opt.cap*1.8+20:raise TimeoutError('uniform tree counter cap')
                time.sleep(.3)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(log.read_text().splitlines()[-4:])
    out=[];refs={}
    for fn in ('root-profile-rates.jsonl','additional-root-rates.jsonl'):
        for line in (COST/fn).read_text().splitlines():
            z=json.loads(line);refs[z['id']]=z
    oldchecks=0;newchecks=0
    for j,line in enumerate(log.read_text().splitlines()):
        z=line.split();i,k,n,miss=map(int,z[:4]);assert i==ids[j];prices=list(map(float,z[4:8]));missing=list(map(float,z[8:12]))
        raw=dict(id=i,signatures=k,placements=n,unknown=miss,separate=prices,uncounted_reserve=missing)
        if i in refs:
            ref=refs[i];assert k==ref['signatures'] and n==ref['placements'] and not miss,(i,k,n,miss)
            if 'separate' in ref:assert max(abs(a-b) for a,b in zip(prices,ref['separate']))<max(prices)*1e-11
            oldchecks+=1
        if opt.detail:
            raw['histograms']={int(a):int(b) for a,b in (t.split('=') for t in z[12].split(','))}
            raw['unknown_terms']={a:int(b) for a,b in (t.split('=') for t in z[13].split(','))} if len(z)>13 else {}
        if j<opt.controls:
            word,q,_,_=data[i];sigs=signatures(word,q)
            assert len(sigs)==k and sum(sigs.values())==n
            repeat=[sum(c*fees.get(fk(s),base[hist(s)])[r] for s,c in sigs.items()) for r in range(4)]
            assert max(abs(a-b) for a,b in zip(repeat,prices))<max(prices)*1e-11
            if opt.detail:
                by=Counter()
                for s,c in sigs.items():by[count_code(hist(s))]+=c
                assert dict(by)==raw['histograms'] and {str(pack(s)):c for s,c in sigs.items() if fk(s) not in fees}==raw['unknown_terms']
            newchecks+=1
        out.append(raw)
    assert len(out)==len(ids);check_stop();dest=COST/('uniform-root-'+opt.label+'.json')
    dest.write_text(json.dumps(dict(rows=out,archived_controls=oldchecks,independent_controls=newchecks,
        native_cpu_s=cpu,elapsed_s=perf_counter()-st),separators=(',',':'))+'\n','ascii')
    print('rows',len(out),'archive checks',oldchecks,'independent checks',newchecks,'unknown median',
          sorted(a['unknown'] for a in out)[len(out)//2],'native CPU',round(cpu,2))
if __name__=='__main__':main()
