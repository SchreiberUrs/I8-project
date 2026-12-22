"""Aggregate ranked lower tariffs with an explicit reserve for any still-unclassified original roots."""
from collections import Counter
from itertools import chain
from pathlib import Path
from time import process_time,perf_counter,sleep
import argparse,json,os,subprocess
import numpy as np
from price_root_profiles import COST,check_stop,read,hist,phase_data,signatures
from uniform_root_prices import unpack,pack,canonical
from exterior_population import sources,fetch,cachefile
from occupied_flow_prices import build,exterior,collaps
from bench_b21_join import single_core,child_cpu

def compiler(folder):
    src=folder/'ExteriorRoots.cs';exe=folder/'ExteriorRoots.exe'
    old=(COST/'root-sector-pilot'/'SectorRoots.cs').read_text()
    a=old.index('static readonly Dictionary<ulong,double[]> Fees');q=old.index('    static ulong Insert(',a)
    b=old.index('    static void SaveExposure()',q);c=old.index('    static void Main(string[] args)',b)
    main=old[c:];x=main.index('LoadPrices(');y=main.index('        for(int a=-4;',x)
    main=main[:x]+'LoadPrices(args[0]);CanonicalFees=true;\n'+main[y:]
    main=main.replace('} SaveExposure();','}')
    code=old[:a]+"""    class Charge { public int[] positions; public long[] values; public bool known; }
    static Dictionary<ulong,Charge> Fees=new Dictionary<ulong,Charge>();
    static int[,] Tag=new int[512,3];
"""+old[q:b]+"""    static void LoadPrices(string file){
        foreach(string line in File.ReadLines(file)){
            var t=line.Split(' ');ulong key=ulong.Parse(t[0]);int bin=int.Parse(t[1]),tag=int.Parse(t[2]);
            var pos=new List<int>();var nums=new List<long>();
            for(int i=3;i<t.Length;i++){long v=long.Parse(t[i]);if(v!=0){pos.Add(bin*28+(tag==1?0:25)+i-3);nums.Add(v);}}
            Fees.Add(key,new Charge{positions=pos.ToArray(),values=nums.ToArray(),known=tag==1});
        }
    }
    static void Measure(string word,int id,bool detail){
        Frequencies.Clear();Histograms.Clear();
        for(int v=1;v<full;v++)for(int f=0;f<3;f++)Tag[v,f]=1+32*f+2*(w[v,0]+4)+(sizes[v]>1?1:0);
        foreach(int[] row in partitions[full]){
            if(row.Length<2)continue;bool ok=true;foreach(int v in row)if(live[v]==0){ok=false;break;}
            if(ok)Join(row,0,0,0);
        }
        var counts=new long[112];int unknown=0,total=0;
        foreach(var kv in Frequencies){
            var f=Fees[FeeKey(kv.Key)];int mult=kv.Value;total+=mult;if(!f.known)unknown+=mult;
            for(int i=0;i<f.positions.Length;i++)counts[f.positions[i]]+=mult*f.values[i];
        }
        Console.WriteLine(id+" "+Frequencies.Count+" "+total+" "+unknown+" "+string.Join(" ",counts));
    }
"""+main
    if not exe.exists() or not src.exists() or src.read_text()!=code:
        src.write_text(code,'ascii');csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],cwd=folder,
                       env=dict(os.environ,TEMP=str(folder),TMP=str(folder)),check=True,timeout=40)
    return exe

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('--normal',action='store_true');z=ap.parse_args();assert z.label.isalnum()
    check_stop();single_core();tic=process_time();old,_=build();native,digest=exterior(old);folder=native.parent
    exe=compiler(folder);origin,db=sources();raw=fetch(cachefile(folder,digest,'bare'));comp=fetch(cachefile(folder,digest,'compiled'))
    normal_counts={}
    if z.normal:
        from normal_population import merged
        raw,normal_counts['bare']=merged('bare');comp,normal_counts['compiled']=merged('compiled')
    sectors=[list(range(12)),list(range(12,24)),[24]];prior=read(COST/'uniform-root-frozen.json')['rows']
    expected=read(COST/'uniform-root-census.json')['rows'];_,phase,g=phase_data()
    units=np.array([[[phase[r][str(n)]['physical'],phase[r][str(n)]['FP'],g[str(n)]] for n in (4,6,8,10)] for r in range(4)])
    from hashlib import sha256
    tariffs=folder/'cell-rates.txt';ipt=COST/'root-all-pilot'/'cases.txt';out=folder/('sums-'+z.label+'.txt')
    with tariffs.open('w',encoding='ascii') as f:
        for k,v in origin.items():
            n=len(unpack(k));bin=max(0,(n-3)//2);cnt=raw.get(k,v);assert len(cnt) in (3,25)
            f.write(' '.join(map(str,[k,bin,int(k in raw),*cnt]))+'\n')
    with ipt.open() as inp,out.open('w') as op:
        proc=subprocess.Popen([str(exe),str(tariffs)],cwd=folder,stdin=inp,stdout=op,stderr=subprocess.STDOUT)
        st=perf_counter()
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>160 or perf_counter()-st>240:raise TimeoutError('native census')
                sleep(.4)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(out.read_text().splitlines()[-5:])
    frozen=read(COST/'exterior-flow-allexterior.json')['rows'];extra={r['id']:r['selected'] for r in frozen}
    data=[];new=[0]*4;unknown=total=checks=0
    probes={0,31,4019,9937,13604,17276}
    with out.open() as f:
        for i,line in enumerate(f):
            idx,ns,nt,miss,*cs=map(int,line.split());assert i==idx and len(cs)==112
            assert ns==expected[i]['signatures'] and nt==expected[i]['placements']
            S=np.array(cs,dtype=np.int64).reshape(4,28);unknown+=miss;total+=nt
            if i in probes:
                word,q,_,_=db[i];counts=np.zeros((4,28),dtype=np.int64)
                for sig,c in signatures(word,tuple(q)).items():
                    k=pack(canonical(sig));b=max(0,(len(sig)-3)//2);start=0 if k in raw else 25
                    v=raw.get(k,origin[k]);counts[b,start:start+len(v)]+=c*np.array(v)
                assert np.array_equal(counts,S);checks+=1
            costs=np.zeros(4);expanded=np.zeros(4)
            for j,cols in enumerate(sectors):
                priced=units[:,:,j]@S[:,cols];reserve=units[:,:,j]@S[:,25+j]
                sep=priced.sum(axis=1)+reserve;expanded+=sep
                if i in comp:
                    compiled=units[:,3,j,None]*np.array(comp[i])[cols]
                    offer=np.minimum(compiled.sum(axis=1),np.minimum(compiled,priced).sum(axis=1)+reserve)
                else:
                    offer=np.minimum(units[:,3,j]*db[i][3][j],sep)
                costs+=offer
            selected=np.minimum(costs,prior[i]['separate'])
            if i in extra:selected=np.minimum(selected,extra[i])
            for j in range(4):new[j]+=int(selected[j]<prior[i]['separate'][j]*(1-1e-11))
            data.append(dict(id=i,separate=selected.tolist()))
    assert len(data)==17277 and total==208143132 and checks==len(probes)
    result=dict(rows=data,source=digest,known_bare=len(raw),known_compiled=len(comp),all_keys=len(origin),
                normal_counts=normal_counts,total_placements=total,placements_on_historical_reserve=unknown,native_cpu_s=cpu,
                python_cpu_s=process_time()-tic,independent_profiles=checks,improvements=new)
    check_stop();(COST/('uniform-root-'+z.label+'.json')).write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print('raw',len(raw),'compiled',len(comp),'uncategorized placements',unknown,'better',new,
          'native CPU',round(cpu,2),'python CPU',round(result['python_cpu_s'],2),flush=True)
if __name__=='__main__':main()
