"""Choose expanded or compiled stationary symbols separately in the three disjoint A22 sums."""
from pathlib import Path
from time import perf_counter,process_time
import json,os,subprocess,time
from uniform_root_prices import pack,canonical,unpack,prepare,build,count_code
from price_root_profiles import A,COST,ULTRA,read,phase_data,persisted_counts,encode,hist,signatures,check_stop
from bench_b21_join import single_core,child_cpu

def main():
    check_stop();single_core();st=process_time();data,unused,fees,_=prepare(True);src=build().with_suffix('.cs')
    d=COST/'root-sector-pilot';d.mkdir(exist_ok=True);exe=d/'SectorRoots.exe';source=d/'SectorRoots.cs'
    code=src.read_text();a=code.index('static readonly Dictionary<ulong,double[]> Fees');b=code.index('static void Main(',a)
    frag=code[a:b].replace('new double[4]','new double[12]').replace('i<4','i<12')
    assert frag.count('i<12')==5
    source.write_text(code[:a]+frag+code[b:],'ascii')
    env=dict(os.environ,TEMP=str(d),TMP=str(d));csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(source)],cwd=d,env=env,check=True,timeout=40)
    old=read(ULTRA/'simplex-global-profile-price-02468.json')['rows']
    units,phase,group=phase_data()
    known={}
    def add(s,v):
        key=pack(canonical(s))
        if key in known:assert known[key]==v
        known[key]=v
    for sig,val in persisted_counts().items():add(sig,val)
    for word,q,sig,bare in data:add(sig,bare)
    for line in (COST/'uniform-extra-counts.jsonl').read_text().splitlines():
        s,v=json.loads(line);add(s,v)
    assert known.keys()==fees.keys()
    def rates(k,v):
        n=sum(map(int,k.split(',')));u=str(max(4,n+n%2))
        return [v[j]*(phase[r][u]['physical'] if j==0 else phase[r][u]['FP'] if j==1 else group[u]) for r in range(4) for j in range(3)]
    def charge(k,v):
        generic=units[k]['orbits']
        return rates(k,[min(a,b) for a,b in zip(v,generic)])
    tariffs=d/'rates.txt'
    with tariffs.open('w',encoding='ascii') as f:
        for k,x in units.items():f.write('H '+str(count_code(k))+' '+' '.join(map(repr,rates(k,x['orbits'])))+'\n')
        for key,v in known.items():f.write('R '+str(key)+' '+' '.join(map(repr,charge(hist(unpack(key)),v)))+'\n')
    ip=COST/'root-all-pilot'/'cases.txt';log=d/'raw.txt';rows=[]
    assert sum(1 for _ in ip.open())==len(data)
    with ip.open(encoding='ascii') as inf,log.open('w',encoding='ascii') as f:
        proc=subprocess.Popen([str(exe),str(tariffs),'-','canon'],stdin=inf,stdout=f,stderr=subprocess.STDOUT,cwd=d);tt=perf_counter()
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>100 or perf_counter()-tt>150:raise TimeoutError('sector roots')
                time.sleep(.3)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(log.read_text().splitlines()[-3:])
    reference=read(COST/'uniform-root-census.json')['rows']
    probes={0,1,31,824,8507,15200,17276};checks=0;gains=[0]*4;modes=[{} for _ in range(4)]
    for i,line in enumerate(log.read_text().splitlines()):
        entry=line.split();idx,ns,n,miss=map(int,entry[:4]);assert i==idx and not miss
        cut=list(map(float,entry[4:16]));w,k,q,oldrow,raw,compiled=old[i];cp=rates(k,compiled)
        assert ns==reference[i]['signatures'] and n==reference[i]['placements']
        if i in probes:
            word,qs,_,_=data[i];terms=signatures(word,tuple(qs));cs=[0.]*12
            for s,mul in terms.items():
                cc=charge(hist(s),known[pack(canonical(s))])
                for j in range(12):cs[j]+=mul*cc[j]
            assert all(abs(a-b)<=max(1e-5,abs(b)*1e-11) for a,b in zip(cut,cs));checks+=1
        out=[];split=[]
        for r in range(4):
            e=cut[3*r:3*r+3];c=cp[3*r:3*r+3]
            tag=''.join('s' if a<b else 'c' for a,b in zip(e,c));price=sum(min(a,b) for a,b in zip(e,c))
            modes[r][tag]=modes[r].get(tag,0)+1
            first=min(reference[i]['separate'][r],sum(c))
            if price<first*(1-1e-11):gains[r]+=1
            out.append(min(price,reference[i]['separate'][r]));split.append(tag)
        rows.append(dict(id=i,separate=out,sector_expanded=cut,sector_compiled=cp,choice=split))
    assert len(rows)==len(data) and checks==len(probes)
    result=dict(rows=rows,prior_bettered=gains,choices=modes,independent_controls=checks,native_cpu_s=cpu,python_cpu_s=process_time()-st)
    check_stop();(COST/'uniform-root-sector.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print('profiles',len(rows),'expanded/compiled minimum improved',gains,'controls',checks,'native CPU',round(cpu,2),'python CPU',round(result['python_cpu_s'],2),flush=True)
if __name__=='__main__':main()
