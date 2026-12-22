"""Compare ordered theta counts with and without right-hub endpoint compatibility."""
from hashlib import sha256
from pathlib import Path
from time import process_time,perf_counter
import argparse,json,os,subprocess
from price_root_profiles import A,COST,check_stop,read,encode,lines_for,orbit_counts,signatures
from bench_b21_join import single_core,child_cpu

BUILD=COST/'hub-pilot'
def splice(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)
def build():
    check_stop();BUILD.mkdir(exist_ok=True)
    orig=(A/'A0022Flow.cs').read_text(encoding='utf-8-sig');add=(COST/'HubEndpointMethods.csfrag').read_text()
    mark='    static long[] Calculate(int[][] weights){'
    ss=splice(orig,mark,add+'\n'+mark)
    ss=splice(ss,'Setup(weights);var P=Paths(0,3);','Setup(weights);terminal=new long[2,3,3,N,9];var P=Paths(0,3);')
    ss=splice(ss,'if(src==null)continue;long sum=0;','if(src==null)continue;if(start==0)RecordEnd(a,cur,used,src);long sum=0;')
    ss=splice(ss,'return new[]{p/12,f/2,bare/2};','return new[]{p/12,f/2,bare/2}.Concat(EndpointDelta(C,P,bare)).ToArray();')
    ss=splice(ss,'new[]{"",".."}','new[]{"","..","../.."}')
    src=BUILD/'HubFlow.cs';exe=BUILD/'HubFlow.exe'
    env=dict(os.environ,TEMP=str(BUILD),TMP=str(BUILD))
    if not exe.exists() or not src.exists() or src.read_text(encoding='utf-8')!=ss:
        src.write_text(ss,encoding='utf-8')
        csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],cwd=COST,env=env,check=True,timeout=35)
    return exe,env,sha256(orig.encode()).hexdigest(),sha256(add.encode()).hexdigest()
def counted(words,exe,env):
    check_stop();st=perf_counter();payload='\n'.join(lines_for(words))+'\n'
    proc=subprocess.Popen([str(exe)],cwd=COST,env=env,text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    try:o,_=proc.communicate(payload,timeout=120)
    except subprocess.TimeoutExpired:
        proc.kill();proc.communicate();raise
    assert proc.returncode==0
    rows=[]
    for i,line in enumerate(o.splitlines()):
        row=list(map(int,line.split()));assert row[0]==i and len(row)==9
        assert row[4]>=row[7] and row[5]+row[6]==row[7]
        rows.append(row[1:])
    assert len(rows)==len(words)
    return rows,perf_counter()-st,child_cpu(proc)

def main():
    par=argparse.ArgumentParser();par.add_argument('--ids',default='');par.add_argument('--pilot',action='store_true')
    par.add_argument('--batch',type=int,default=12);par.add_argument('--seconds',type=int,default=180)
    a=par.parse_args();check_stop();single_core();st=perf_counter();cpu=process_time();exe,env,orig,add=build()
    cats=[('HHH',(-4,-4,-4)),('HHH',(-4,0,4)),('CCC',(-2,-2,-2)),
          ('HHCC',(-4,-4,0,2)),('HCCSS',(-4,-2,-2,1,3))]
    if a.ids:
        from refine_portfolio import BothMenus
        m=BothMenus()
        for i in map(int,a.ids.split(',')):cats.append((m.word[i],tuple(m.q[i])))
    if not a.pilot:cats=cats[5:]
    cases={}
    for w,qs in cats:
        key=tuple(sorted(encode('HCS'.index(f),q,0) for f,q in zip(w,qs)))
        cases[key]=(w,qs)
    sums={};target=COST/'hub-endpoint-counts.jsonl';old={}
    if target.exists():
        for line in target.read_text().splitlines():
            s,v=json.loads(line);old[tuple(s)]=v
    if not a.pilot:
        for w,qs in cats:
            for x in signatures(w,qs):cases.setdefault(x,(w,qs))
    jobs=[s for s in sorted(cases,key=lambda s:(-len(s),s)) if s not in old]
    native=0.;ct=0;done=[]
    for i in range(0,len(jobs),a.batch):
        if perf_counter()-st>=a.seconds:break
        ss=jobs[i:i+a.batch];rows,wall,ncpu=counted(ss,exe,env)
        baseline,_=orbit_counts(ss)
        with target.open('a',encoding='ascii') as f:
            for k,v in zip(ss,rows):
                assert v[:3]==baseline[k] and v[-1]<=v[0]
                old[k]=v;done.append([k,v]);f.write(json.dumps([k,v],separators=(',',':'))+'\n')
        native+=ncpu;ct+=len(rows)
        if a.pilot:
            for k,v in zip(ss,rows):print('input',cases[k],'physical',v[0],'eligible',v[3],'dead',v[6],'safe orbit saving',v[-1],flush=True)
    print('finished',ct,'remaining',len(jobs)-ct,'native CPU',round(native,3),'wall',round(perf_counter()-st,3),flush=True)
    rec=dict(pilot=a.pilot,ids=a.ids,completed=ct,remaining=len(jobs)-ct,native_cpu_s=native,python_cpu_s=process_time()-cpu,
             elapsed_s=perf_counter()-st,original_digest=orig,method_digest=add)
    if a.pilot:rec['samples']=[[list(k),v] for k,v in old.items() if k in cases]
    check_stop();(COST/('hub-endpoint-pilot.json' if a.pilot else 'hub-endpoint-run.json')).write_text(json.dumps(rec,indent=2)+'\n','ascii')
if __name__=='__main__':main()
