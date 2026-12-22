"""Validate deferred three-direction coefficients on the signed B21 physical gravitino kernels."""
from fractions import Fraction as Q
from time import process_time,perf_counter,sleep
from pathlib import Path
import json,os,subprocess,sys
from one_center_upper import primitive
from price_root_profiles import COST,read,check_stop
from bench_b21_join import WORK,FILES,SOURCES,child_cpu,single_core
def main():
    sys.set_int_max_str_digits(0);check_stop();single_core();st=process_time()
    rule=read(COST/'ternary-upper-lines-0-cheap.json');prior=read(COST/'b21-adjoint-mixedsix.json')
    original=prior['rows'];leg=original[0]['row'][2];key=COST/f'b21-right-spin-bank-{1-leg}.txt'
    bank=[tuple(map(int,line.split())) for line in key.read_text().splitlines()];dim=(len(bank)-1)//2
    v=bank[1+dim:4+dim];assert dim==24 and len(v)==3
    candidates=[primitive(tuple(map(int,r['fiber'])))[0] for r in rule['terms'] if all(int(q) for q in r['fiber'])]
    high=max(candidates,key=lambda a:max(abs(x).bit_length() for x in a))
    inputs=[(1,0,0),(0,1,0),(0,0,1),(2,-3,5),high]
    waves=[tuple(sum(k*s for k,s in zip(c,x)) for x in zip(*v)) for c in inputs]
    folder=COST/'b21-ternary-height';folder.mkdir(exist_ok=True);old=COST/'b21-adjoint-pilot'
    data=folder/'waves.txt';data.write_text(''.join(' '.join(map(str,w))+'\n' for w in waves),'ascii')
    frag=(COST/'HeightB21.csfrag').read_text().replace('waves[0],waves[1]','waves[0],waves[1],waves[2]').replace('i<2;i++','i<3;i++')
    seed=(old/'AdjointBench.cs').read_text();src=folder/'TernaryBench.cs';exe=folder/'TernaryBench.exe'
    source=seed[:seed.index('    static void Batch(string[] args)')]+frag+'}\n'
    if not src.exists() or src.read_text()!=source or not exe.exists():
        src.write_text(source,'ascii');compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21OddMetric',
                        '/out:'+str(exe),*[str(WORK/n) for n in SOURCES],str(src)],cwd=folder,check=True,timeout=40,
                        env=dict(os.environ,TEMP=str(folder),TMP=str(folder)))
    cases=';'.join(','.join(map(str,r['row'])) for r in original);log=folder/'native.txt';clock=perf_counter()
    with log.open('w',encoding='ascii') as out:
        proc=subprocess.Popen([str(exe),*[str(WORK/f) for f in FILES],str(old/'mom.txt'),cases,str(data)],cwd=folder,stdout=out,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>105 or perf_counter()-clock>160:raise TimeoutError('signed single-core ternary replay')
                sleep(.3)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(log.read_text().splitlines()[-5:])
    records=[l.split() for l in log.read_text().splitlines()];sc=[r for r in records if r[0]=='SCALARW']
    result={(int(w),int(j)):Q(int(n),int(d)) for tag,w,j,n,d in (r for r in records if r[0]=='VALUE')}
    detail=[]
    for i,k in enumerate(inputs):
        now=perf_counter();ex=[sum(x*Q(y) for x,y in zip(k,r['signed_basis_values'])) for r in original];elapsed=perf_counter()-now
        assert [result[i,j] for j in range(6)]==ex and all(ex)
        detail.append(dict(physical_bits=max(abs(t).bit_length() for t in waves[i]),coefficient_bits=max(abs(t).bit_length() for t in k),
                           wall_s=float(sc[i][2]),cpu_s=float(sc[i][3]),deferred_application_s=elapsed,exact_nonzero=len(ex)))
    trans=next(r for r in records if r[0]=='TRANSPOSE');prep=next(r for r in records if r[0]=='PREP');wt=next(r for r in records if r[0]=='WAVES')
    out=dict(inputs=detail,physical_subrows=[r['row'] for r in original],three_basis_transposition_wall_s=float(trans[1]),
        three_basis_transposition_cpu_s=float(trans[2]),preparation_s=float(prep[1]),five_waves_s=float(wt[2]),archive_checks=30,
        native_cpu_s=cpu,python_cpu_s=process_time()-st)
    check_stop();(COST/'b21-ternary-height.json').write_text(json.dumps(out,indent=2)+'\n','ascii')
    print([(r['coefficient_bits'],r['wall_s']) for r in detail],'three basis',trans[1:],'native CPU',cpu,flush=True)
if __name__=='__main__':main()
