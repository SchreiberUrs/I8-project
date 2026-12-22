"""Compare literal large physical waves to a deferred scalar combination in integrated B21 subrows."""
from fractions import Fraction
from math import gcd
from time import process_time,perf_counter,sleep
from pathlib import Path
import json,os,subprocess,sys
from price_root_profiles import COST,read,check_stop
from bench_b21_join import WORK,FILES,SOURCES,child_cpu,single_core

def main():
    sys.set_int_max_str_digits(0);check_stop();single_core();st=process_time()
    prior=read(COST/'b21-adjoint-mixedsix.json');original=prior['rows'];leg=original[0]['row'][2]
    bank=[list(map(int,line.split())) for line in (COST/f'b21-right-spin-bank-{1-leg}.txt').read_text().splitlines()]
    d=(len(bank)-1)//2;u,v=bank[1+d:3+d];assert d==24
    rule=read(COST/'upper-polarization-factors.json')
    def highest(mode):
        choices=[tuple(map(int,p)) for row in rule['rows'] for scale,vs in row[mode] for p in vs if all(int(x) for x in p)]
        return max(choices,key=lambda p:max(abs(t).bit_length() for t in p))
    coeff=[(1,0),(0,1),(2,-3),highest('edge'),highest('factored')]
    assert [max(abs(x).bit_length() for x in p) for p in coeff[-2:]]==[2659,7627]
    folder=COST/'b21-height-pilot';folder.mkdir(exist_ok=True);old=COST/'b21-adjoint-pilot'
    data=folder/'waves.txt';data.write_text(''.join(' '.join(str(x*a+y*b) for a,b in zip(u,v))+'\n' for x,y in coeff),'ascii')
    seed=(old/'AdjointBench.cs').read_text();src=folder/'HeightBench.cs';exe=folder/'HeightBench.exe'
    source=seed[:seed.index('    static void Batch(string[] args)')]+(COST/'HeightB21.csfrag').read_text()+'}\n'
    if not src.exists() or src.read_text()!=source or not exe.exists():
        src.write_text(source,'ascii');compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21OddMetric',
                        '/out:'+str(exe),*[str(WORK/n) for n in SOURCES],str(src)],cwd=folder,check=True,timeout=40,
                       env=dict(os.environ,TEMP=str(folder),TMP=str(folder)))
    cases=';'.join(','.join(map(str,r['row'])) for r in original);log=folder/'native.txt';clock=perf_counter()
    with log.open('w',encoding='ascii') as out:
        proc=subprocess.Popen([str(exe),*[str(WORK/f) for f in FILES],str(old/'mom.txt'),cases,str(data)],cwd=folder,
                              stdout=out,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>115 or perf_counter()-clock>170:raise TimeoutError('single-core signed height control')
                sleep(.3)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise ValueError(log.read_text().splitlines()[-5:])
    rows=[line.split() for line in log.read_text().splitlines()];val={(int(w),int(j)):Fraction(int(n),int(d)) for head,w,j,n,d in (r for r in rows if r[0]=='VALUE')}
    detail=[];direct=[r for r in rows if r[0]=='SCALARW']
    for i,(x,y) in enumerate(coeff):
        values=[val[i,j] for j in range(6)];tic=perf_counter()
        expected=[x*Fraction(r['signed_basis_values'][0])+y*Fraction(r['signed_basis_values'][1]) for r in original]
        deferred=perf_counter()-tic;assert values==expected and all(values)
        detail.append(dict(coefficient_bits=max(abs(x).bit_length(),abs(y).bit_length()),actual_input_bits=max(abs(x*a+y*b).bit_length() for a,b in zip(u,v)),
            scalar_wall_s=float(direct[i][2]),scalar_cpu_s=float(direct[i][3]),deferred_application_s=deferred,
            verified_nonzero=len(values),answer_bits=[abs(t.numerator).bit_length() for t in values]))
    trans=next(r for r in rows if r[0]=='TRANSPOSE');prep=next(r for r in rows if r[0]=='PREP');waves=next(r for r in rows if r[0]=='WAVES')
    rec=dict(rows=detail,cases=[r['row'] for r in original],preparation_s=float(prep[1]),five_physical_wave_compilations_s=float(waves[2]),
             two_basis_transposed_wall_s=float(trans[1]),two_basis_transposed_cpu_s=float(trans[2]),
             archive_exact_matches=30,native_cpu_s=cpu,python_cpu_s=process_time()-st)
    check_stop();(COST/'b21-height-control.json').write_text(json.dumps(rec,indent=2)+'\n','ascii')
    print('wave bits and direct times',[(r['coefficient_bits'],r['scalar_wall_s']) for r in detail],'two-basis transpose',trans[1:],'CPU',cpu,flush=True)
if __name__=='__main__':main()
