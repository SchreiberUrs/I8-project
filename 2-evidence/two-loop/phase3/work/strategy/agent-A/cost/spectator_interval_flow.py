"""Conservative two-axis graph inventory for a product of definite spectator weights in intervals.

External subset weights are clipped by conservation. The minimum local
angular charge is used at each vertex independently, retaining every word
of every globally permitted assignment. One-axis clocks remain separate.
"""
import json,os,subprocess
from pathlib import Path
from hashlib import sha256
from time import perf_counter,process_time
from hub_endpoint_inventory import splice
from price_root_profiles import A,COST,check_stop,read
from bench_b21_join import single_core,child_cpu

BUILD=COST/'spectator-interval-pilot'
ADDED=r'''
    static int[] qLow,qHigh;
    static void Intervals(int[][] weights){
        var lows=new int[N];var highs=new int[N];
        qLow=new int[N];qHigh=new int[N];
        for(int m=1;m<N;m++){
            int bit=m&-m,j=0;while((1<<j)!=bit)j++;
            int l=weights[1][j],h=weights[2][j];if(l>h||(l-h)%2!=0)throw new Exception("bad weight set");
            lows[m]=lows[m^bit]+l;highs[m]=highs[m^bit]+h;
        }
        if(lows[full]>0||highs[full]<0||lows[full]%2!=0)throw new Exception("unbalanced weight range");
        for(int m=0;m<N;m++){
            qLow[m]=Math.Max(lows[m],-highs[full^m]);qHigh[m]=Math.Min(highs[m],-lows[full^m]);
            if(qHigh[m]<qLow[m]||(qHigh[m]-qLow[m])%2!=0)throw new Exception("inconsistent range");
        }
    }
    static bool FitsSubset(int m,int x,int y,int z,int d){
        if((y+qLow[m])%2!=0)return false;
        int c=Math.Max(qLow[m],Math.Min(qHigh[m],-y));
        return Fits(x,y+c,z,d);
    }
'''
def build():
    check_stop();BUILD.mkdir(exist_ok=True)
    raw=(A/'A0022Flow.cs').read_text(encoding='utf-8-sig');s=raw
    s=splice(s,'    static string Key(',ADDED+'\n    static string Key(')
    s=splice(s,'return a+","+b+","+c+","+q[m,0]+","+q[m,1]+","+q[m,2]+","+d;',
            'return a+","+b+","+c+","+q[m,0]+","+qLow[m]+","+qHigh[m]+","+d;')
    s=splice(s,'v[1]==q[m,1]&&v[2]==q[m,2]','v[1]>=qLow[m]&&v[1]<=qHigh[m]&&(v[1]-qLow[m])%2==0&&v[2]==0')
    s=splice(s,'if(Fits(q[m,0]+A[i][0]+B[j][0],q[m,1]+A[i][1]+B[j][1],q[m,2]+A[i][2]+B[j][2],d)',
               'if(FitsSubset(m,q[m,0]+A[i][0]+B[j][0],A[i][1]+B[j][1],A[i][2]+B[j][2],d)')
    s=splice(s,'if(Fits(q[m,0]+x[0]+y[0]+z[0],q[m,1]+x[1]+y[1]+z[1],q[m,2]+x[2]+y[2]+z[2],d))',
               'if(FitsSubset(m,q[m,0]+x[0]+y[0]+z[0],x[1]+y[1]+z[1],x[2]+y[2]+z[2],d))')
    s=splice(s,'if(dressed)Profiles();','Intervals(weights);if(dressed)Profiles();')
    s=splice(s,'k=t.Length-5;if(k<1||k>3)throw new Exception("axis count");','k=2;if(t.Length!=8)throw new Exception("interval count");')
    s=splice(s,'new[]{"",".."}','new[]{"","..","../.."}')
    src=BUILD/'IntervalFlow.cs';exe=BUILD/'IntervalFlow.exe';env=dict(os.environ,TEMP=str(BUILD),TMP=str(BUILD))
    if not exe.exists() or not src.exists() or src.read_text('utf-8')!=s:
        src.write_text(s,'utf-8');csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],cwd=COST,env=env,check=True,timeout=30)
    return exe,env,sha256(raw.encode()).hexdigest()
def execute(exe,env,lines,limit=100):
    check_stop();p=subprocess.Popen([str(exe)],cwd=COST,env=env,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    try:o,e=p.communicate('\n'.join(lines)+'\n',timeout=limit)
    except subprocess.TimeoutExpired:p.kill();p.communicate();raise
    if p.returncode:raise RuntimeError(e[-1800:])
    out=[list(map(int,s.split())) for s in o.splitlines()]
    assert len(out)==len(lines) and all(len(v)==4 and v[0]==i for i,v in enumerate(out))
    return [v[1:] for v in out],child_cpu(p)
def line(i,mode,word,q,extra):
    return ' '.join([str(i),word,mode,'tight','0']+[','.join(map(str,x)) for x in [q]+list(extra)])
def intervals(word,q):
    # Exact extremal heights at fixed main-axis weight, for a second physical
    # rotation among the otherwise unused tangent directions.
    caps={'H':{0:4,2:2,4:0},'C':{0:2,2:2},'S':{1:3,3:1}}
    h=[caps[f][abs(t)] for f,t in zip(word,q)];return [-x for x in h],h

def control():
    single_core();st=perf_counter();exe,env,digest=build();native=A/'A0022Flow.exe';cases=[
        ('HHH',(-4,0,4),[(0,0,0),(0,0,0)]),
        ('HCCSS',(-4,-2,2,1,-1),[(0,0,0,1,-1),(0,-2,2,1,-1)]),
        ('HHCCSS',(-4,2,-2,0,-1,1),[(0,2,0,0,-1,-1),(0,0,2,-2,1,-1)]),
        ('HHHCCCCSS',(-4,-4,4,0,0,0,0,-1,1),[(0,0,0,0,0,0,0,1,-1),(0,0,0,-2,2,-2,2,1,-1)])]
    jobs=[];exact=[];one=[];records=[]
    for word,q,ss in cases:
        lo,hi=intervals(word,q)
        for mode in ('ward','dressed'):
            wide=len(jobs);jobs.append(line(wide,mode,word,q,(lo,hi)))
            si=len(one);one.append(line(si,mode,word,q,()))
            for fixed in ss:
                assert sum(fixed)==0 and all(l<=x<=h and (x-l)%2==0 for l,x,h in zip(lo,fixed,hi))
                j=len(jobs);jobs.append(line(j,mode,word,q,(fixed,fixed)))
                k=len(exact);exact.append(line(k,mode,word,q,(fixed,)));records.append((wide,j,k,si))
    x,ct=execute(exe,env,jobs);y,cy=execute(native,env,exact);mono,cm=execute(native,env,one)
    for i,j,k,h in records:
        assert x[j]==y[k] and all(a<=b<=c for a,b,c in zip(y[k],x[i],mono[h])),(i,j,k,h,y[k],x[i],mono[h])
    d=dict(archive_source=digest,cases=cases,exact_comparisons=len(records),clock_s=perf_counter()-st,
           native_cpu_s=ct+cy+cm,interval=x,exact=y,one_axis=mono)
    check_stop();(COST/'spectator-interval-controls.json').write_text(json.dumps(d,indent=2)+'\n','ascii')
    print('exact two-axis comparisons',len(records),'cpu',ct+cy+cm,'wall',perf_counter()-st,flush=True)

if __name__=='__main__':control()
