"""Single-core timing of a full physical polarization bank on matched signed odd subrows."""
from fractions import Fraction
from pathlib import Path
from time import perf_counter
import argparse,gzip,json,os,subprocess,time
from price_root_profiles import COST,check_stop
from bench_b21_join import WORK,FILES,SOURCES,FILTER,SKIP,child_cpu,single_core
import sys
from price_root_profiles import A
sys.path.insert(0,str(A))
import physical_gravitino_cut
from flint import fmpq_mat

def coordinates(B,old):
    a=fmpq_mat(B);unused,r=a.rref();assert r==len(B);R,_=a.rref()
    c=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(r)]
    v=fmpq_mat([[row[j] for row in B] for j in c]).solve(fmpq_mat([[old[j]] for j in c]))
    assert a.transpose()*v==fmpq_mat([[x] for x in old])
    return [Fraction(str(v[i,0])) for i in range(r)]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('mode',choices=('sparse','mixed'))
    ap.add_argument('rows',nargs='+');z=ap.parse_args();assert z.label.isalnum()
    cases=[tuple(map(int,k.split(','))) for k in z.rows];leg=cases[0][2]
    check_stop();single_core();st=perf_counter();folder=COST/'b21-adjoint-pilot';folder.mkdir(exist_ok=True)
    old=(WORK/'B21OddMetric.cs').read_text(encoding='utf-8-sig');join=(COST/'OddJoinMethods.cs').read_text()
    scalar=(COST/'ScalarB21Methods.csfrag').read_text();adj=(COST/'AdjointB21Methods.csfrag').read_text()
    i=old.index('        using(var f=B21Mixed.Zipped(a[1]))');j=old.index('        for(int i=0;i<Sdim;i++){',i)
    k=old.index('    static int Main(string[] a)')
    src=folder/'AdjointBench.cs';src.write_text(old[:i]+FILTER+old[j:k]+SKIP+join[:join.index('    static void Bench(int[] item)')]+
        scalar[:scalar.index('    static void Bench(int[] item)')]+adj+'}\n','ascii')
    csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe';exe=folder/'AdjointBench.exe'
    env=dict(os.environ,TEMP=str(folder),TMP=str(folder))
    subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21OddMetric',
                    '/out:'+str(exe),*[str(WORK/n) for n in SOURCES],str(src)],cwd=COST,env=env,check=True,timeout=35)
    site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta']
    mom=[[sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]+ps[-2:]
    text=folder/'mom.txt';text.write_text('\n'.join(' '.join(map(str,u)) for u in mom)+'\n','ascii')
    bank=COST/f'b21-right-spin-bank-{1-leg}.txt';data=[list(map(int,line.split())) for line in bank.read_text().splitlines()]
    d=(len(data)-1)//2;B=data[1:1+d] if z.mode=='sparse' else data[1+d:];coeffs=coordinates(B,data[0])
    log=folder/(z.label+'.txt')
    with log.open('w',encoding='ascii') as fp:
        proc=subprocess.Popen([str(exe),*[str(WORK/f) for f in FILES],str(text),';'.join(z.rows),str(bank),z.mode],
                              stdout=fp,stderr=subprocess.STDOUT,cwd=COST,env=env)
        try:
            while proc.poll() is None:
                check_stop()
                if perf_counter()-st>380 or child_cpu(proc)>320:raise TimeoutError('bounded one-worker test')
                time.sleep(.5)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    entries=[line.split() for line in log.read_text().splitlines()]
    if proc.returncode:raise RuntimeError(str(entries[-7:]))
    out=[];extra={}
    for j,case in enumerate(cases):
        v,m,l,f=case;old=next(t for t in entries if t[0]=='ORIGINAL' and tuple(map(int,t[1:5]))==case)
        with gzip.open(WORK/'B21-odd-metric'/f'v{v:03}.txt.gz','rt') as fp:
            ref=[s.split() for s in fp if s.startswith(f's {v} {m} {l} {f} ')]
        assert len(ref)==1 and list(map(int,old[1:]))==list(map(int,ref[0][1:]))
        val=[t for t in entries if t[0]=='VALUE' and int(t[1])==j];assert len(val)==d
        values=[Fraction(int(t[3]),int(t[4])) for t in sorted(val,key=lambda t:int(t[2]))]
        assert sum(q*x for q,x in zip(coeffs,values))==Fraction(int(old[-2]),int(old[-1]))
        out.append(dict(row=case,original=old[-2:],signed_basis_values=list(map(str,values)),nonzeros=sum(bool(x) for x in values)))
    for t in entries:
        if t[0] in ('PREP','SETUP','SEQUENTIAL','REVERSE'):extra[t[0]]=[float(x) for x in t[1:]]
    result=dict(mode=z.mode,rows=out,cohort_dimension=d,left_inverse_weights=list(map(str,coeffs)),
        direct_scalar_and_transpose_agree=True,archive_reconstruction=True,native_cpu_s=cpu,clock_s=perf_counter()-st,stages=extra)
    check_stop();(COST/('b21-adjoint-'+z.label+'.json')).write_text(json.dumps(result,indent=2)+'\n','ascii')
    print('rows',len(out),'independent polarizations',d,'nonzero',[r['nonzeros'] for r in out],'stages',extra,'CPU',cpu)
if __name__=='__main__':main()
