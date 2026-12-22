"""Time exact contractions on the original B21 odd signed metric/RS/form family."""
from pathlib import Path
import argparse, ctypes, gzip, hashlib, json, os, subprocess, time
from price_root_profiles import COST,WORKSPACE,check_stop

WORK=WORKSPACE/'loop'/'two-loop-B'/'work'
BUILDDIR=COST/'b21-pilot'
FILES=['B21-mixed-inputs.bin.gz','B21-full-form-blocks.bin.gz','B21-metric-spin-Hessian.bin.gz',
       'B21-mixed-switches.bin.gz','B21-odd-metric-moments.bin.gz']
SOURCES=['B21Mixed.cs','B21Sew.cs','B21Moment.cs','B21ThreeForm.cs','B21Coupled.cs']
SKIP=r'''
    static byte[] Scratch=new byte[4096];
    static void SkipInteger(BinaryReader r){
        int n=r.ReadInt32();
        while(n>0){int k=r.Read(Scratch,0,Math.Min(n,Scratch.Length)); if(k<=0)throw new EndOfStreamException();n-=k;}
    }
    static void SkipMatrix(BinaryReader r,int nr){
        SkipInteger(r);
        for(int i=0;i<nr;i++){
            int n=r.ReadInt32();
            for(int j=0;j<n;j++){r.ReadInt32();SkipInteger(r);}
        }
    }
'''
FILTER=r'''
        var needA=new bool[128,2];var needB=new bool[2,128,2];
        foreach(var row in Cases){
            int v=row[0],m=row[1],leg=row[2],f=row[3];
            int lm=leg==0?m:127^v^m, rm=127^v^lm;
            needA[v,f]=true;needB[leg,lm,f]=true;needB[1-leg,rm,1]=true;
        }
        using(var f=B21Mixed.Zipped(a[1]))using(var g=B21Mixed.Zipped(a[2])){
            for(int m=0;m<128;m++){
                if(m%8==0) B21Mixed.Control();
                SkipMatrix(f,N);
                if(needA[m,0]){
                    var hc=new M[11];
                    for(int j=0;j<11;j++)hc[j]=B21Coupled.Extend(B21Mixed.ReadMat(f,N),0,1,true,-1);
                    Even[m,0]=B21ThreeForm.Build(hc);
                }else for(int j=0;j<11;j++)SkipMatrix(f,N);
                if(needA[m,1]){
                    var cc=new M[77];for(int j=0;j<77;j++)cc[j]=B21Mixed.ReadMat(f,N);
                    Even[m,1]=B21ThreeForm.Build(cc);
                }else for(int j=0;j<77;j++)SkipMatrix(f,N);
                for(int l=0;l<2;l++){
                    if(needB[l,m,0]) Odd[l,m,0]=GravSwitch(g);
                    else for(int j=0;j<12;j++)SkipMatrix(g,Sdim);
                }
            }
        }
        using(var f=B21Mixed.Zipped(a[3]))for(int l=0;l<2;l++)for(int m=0;m<128;m++)
            if(needB[l,m,1]) Odd[l,m,1]=FormSwitch(B21Mixed.ReadMat(f,330));
            else SkipMatrix(f,330);
'''

def build():
    old=(WORK/'B21OddMetric.cs').read_text(encoding='utf-8-sig')
    left=old.index('        using(var f=B21Mixed.Zipped(a[1]))')
    right=old.index('        for(int i=0;i<Sdim;i++){',left)
    main=old.index('    static int Main(string[] a)')
    full=old[:left]+FILTER+old[right:main]+SKIP+(COST/'OddJoinMethods.cs').read_text()+'}\n'
    src=BUILDDIR/'OddBench.cs';src.write_text(full,encoding='ascii')
    compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    exe=BUILDDIR/'OddBench.exe'
    env={**os.environ,'TEMP':str(BUILDDIR),'TMP':str(BUILDDIR)}
    subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll',
                    '/main:B21OddMetric','/out:'+str(exe),*[str(WORK/n) for n in SOURCES],str(src)],
                   cwd=COST,env=env,check=True,timeout=45)
    return exe,env

def single_core():
    lib=ctypes.WinDLL('kernel32',use_last_error=True)
    proc=ctypes.c_void_p(-1)
    a=ctypes.c_size_t();b=ctypes.c_size_t()
    if not lib.GetProcessAffinityMask(proc,ctypes.byref(a),ctypes.byref(b)):
        raise ctypes.WinError(ctypes.get_last_error())
    if not lib.SetProcessAffinityMask(proc,ctypes.c_size_t(a.value&-a.value)):
        raise ctypes.WinError(ctypes.get_last_error())

def child_cpu(process):
    lib=ctypes.WinDLL('kernel32',use_last_error=True)
    ts=[ctypes.c_ulonglong() for _ in range(4)]
    if not lib.GetProcessTimes(ctypes.c_void_p(int(process._handle)),*(ctypes.byref(t) for t in ts)):
        raise ctypes.WinError(ctypes.get_last_error())
    return (ts[2].value+ts[3].value)/10**7

def run(label,cases):
    check_stop();single_core();BUILDDIR.mkdir(exist_ok=True)
    start=time.perf_counter();exe,env=build()
    data=json.loads((WORK/'B21-site.json').read_bytes());ps=data['momenta']
    momenta=[[sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]+ps[-2:]
    fp=BUILDDIR/'mom.txt';fp.write_text('\n'.join(' '.join(map(str,row)) for row in momenta)+'\n',encoding='ascii')
    keys=';'.join(','.join(map(str,row)) for row in cases)
    outlog=BUILDDIR/('pilot-'+label+'.txt')
    with outlog.open('w',encoding='ascii') as log:
        proc=subprocess.Popen([str(exe),*[str(WORK/n) for n in FILES],str(fp),keys],cwd=COST,
                              env=env,stdout=log,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if time.perf_counter()-start>510 or child_cpu(proc)>480:
                    raise TimeoutError('pilot capped at eight CPU minutes')
                time.sleep(.5)
        finally:
            if proc.poll() is None:
                proc.kill();proc.wait()
        cpu=child_cpu(proc)
    lines=outlog.read_text().splitlines()
    if proc.returncode!=0:
        raise RuntimeError('\n'.join(lines[-7:]))
    outputs=[]
    for line in lines:
        if not line.startswith('BENCH '):
            continue
        z=line.split();v,m,l,f,nz,cyc=map(int,z[1:7]);ref=[]
        for s in gzip.open(WORK/'B21-odd-metric'/('v%03d.txt.gz'%v),'rt'):
            t=s.split()
            if t[:5]==['s',str(v),str(m),str(l),str(f)]:ref.append(t)
        assert len(ref)==1 and list(map(int,ref[0][1:]))==list(map(int,z[1:9]))
        outputs.append(dict(row=[v,m,l,f],nonzero_cartesian=nz,closed_cycles=cyc,
                            integral_num=z[7],integral_den=z[8],right_cells=int(z[9]),right_cycles=int(z[10]),
                            period_codes=int(z[11]),wall_s=list(map(float,z[12:15])),cpu_s=list(map(float,z[15:18]))))
    assert sorted(tuple(x['row']) for x in outputs)==sorted(cases)
    result=dict(methods=['original','right precontraction','both precontractions'],
                archived_row_and_all_projected_coefficients_equal=True,rows=outputs,process_cpu_s=cpu,
                prep_s=float(next(l.split()[1] for l in lines if l.startswith('PREP '))),
                clock_including_build_s=time.perf_counter()-start,
                source_sha256=hashlib.sha256((WORK/'B21OddMetric.cs').read_bytes()).hexdigest())
    (COST/('b21-odd-join-'+label+'.json')).write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print([(x['row'],x['wall_s']) for x in outputs], 'total CPU',cpu,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('label');p.add_argument('rows',nargs='+');args=p.parse_args()
    assert args.label.isalnum()
    run(args.label,[tuple(map(int,s.split(','))) for s in args.rows])
