"""Time two simultaneously varying physical gravitini and verify deferred pencil weights on a signed integral."""
from fractions import Fraction as Q
from itertools import product
from math import gcd,lcm
from pathlib import Path
from time import process_time,perf_counter,sleep
import gzip,os,json,subprocess,sys
from price_root_profiles import COST,read,check_stop
from bench_b21_join import WORK,FILES,SOURCES,child_cpu,single_core

def main():
    sys.set_int_max_str_digits(0);single_core();check_stop();st=process_time()
    prior=read(COST/'block-factors-pencil-0.json');options=[]
    for n,r in enumerate(prior['terms']):
        ds=[[int(x,16) for x in v] for v in r['coords'][2:]];mixed=[v for v in ds if sum(bool(t) for t in v)>1]
        if len(mixed)==2:options.append((min(max(abs(x).bit_length() for x in v) for v in mixed),n,mixed))
    _,sel,high=max(options);folder=COST/'b21-bilinear-height';folder.mkdir(exist_ok=True)
    with gzip.open(WORK/'B21-odd-metric/v127.txt.gz','rt') as f:
        row=next(l.split() for l in f if l.startswith('s 127 0 0 1 '))
    golden=Q(int(row[-2]),int(row[-1]));primes=[p for p in (1009,65521,10007,65537,100003) if int(row[-1])%p][:2]
    assert len(primes)==2;allco=[]
    for side in (0,1):
        raw=[list(map(int,t.split())) for t in (COST/f'b21-right-spin-bank-{side}.txt').read_text().splitlines()]
        assert len(raw)==49;basis=raw[25:28];v=high[side]
        def signed_mod(h,p):return (h+p//2)%p-p//2
        co=[[int(i==j) for i in range(3)] for j in range(3)]+([[2,-3,5]] if side==0 else [[-2,7,1]])
        co+=[[signed_mod(x,2**132) for x in v]]+[[signed_mod(x,p) for x in v] for p in primes]
        waves=[raw[0]]+[[sum(a*b for a,b in zip(c,col)) for col in zip(*basis)] for c in co]
        path=folder/f'bank{side}.txt';path.write_text(''.join(' '.join(map(str,w))+'\n' for w in waves),'ascii');allco.append(co)
    code=(COST/'b21-adjoint-pilot/AdjointBench.cs').read_text().split('    static void Batch(string[] args)')[0]+(COST/'BilinearB21.csfrag').read_text()+'}\n'
    src=folder/'BilinearB21.cs';exe=folder/'BilinearB21.exe'
    if not src.exists() or src.read_text()!=code or not exe.exists():
        src.write_text(code,'ascii');compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21OddMetric',
            '/out:'+str(exe),*[str(WORK/n) for n in SOURCES],str(src)],cwd=folder,env=dict(os.environ,TEMP=str(folder),TMP=str(folder)),timeout=36,check=True)
    log=folder/'native.txt';ts=perf_counter()
    with log.open('w',encoding='ascii') as out:
        proc=subprocess.Popen([str(exe),*[str(WORK/n) for n in FILES],str(COST/'b21-adjoint-pilot/mom.txt'),'case',
                              str(folder/'bank0.txt'),str(folder/'bank1.txt')],cwd=folder,stdout=out,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if child_cpu(proc)>130 or perf_counter()-ts>190:raise TimeoutError('two marked physical legs')
                sleep(.4)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    if proc.returncode:raise RuntimeError(log.read_text().splitlines()[-6:])
    rows=[l.split() for l in log.read_text().splitlines()];values={}
    for r in rows:
        if r[0]=='VALUE':values[int(r[1]),int(r[2])]=Q(int(r[3]),int(r[4]))
    assert values[0,0]==golden;B=[[values[i+1,j+1] for j in range(3)] for i in range(3)]
    def apply(l,r):return sum(l[i]*r[j]*B[i][j] for i,j in product(range(3),repeat=2))
    for k in range(4,8):assert values[k,k]==apply(allco[0][k-1],allco[1][k-1])
    t=perf_counter();exact=apply(*high);defer=perf_counter()-t
    for j,p in enumerate(primes):diff=exact-values[6+j,6+j];assert diff.denominator%p and diff.numerator%p==0
    assert exact and any(v for v in values.values())
    info=dict(subrow=[127,0,0,1],pencil_product=sel,coefficient_bits=[max(abs(x).bit_length() for x in v) for v in high],
              exact_nonzero_basis=sum(bool(v) for row in B for v in row),reference_agrees=True,
              signed_small_basis=[[str(v) for v in row] for row in B],exact_deferred=[hex(exact.numerator),hex(exact.denominator)],
              independent_direct_moduli=primes,final_high_combination_s=defer,stages=[r for r in rows if r[0]!='VALUE'],
              native_cpu_s=cpu,controller_cpu_s=process_time()-st)
    check_stop();(COST/'b21-bilinear-height.json').write_text(json.dumps(info,separators=(',',':'))+'\n','ascii')
    print('signed basis',info['exact_nonzero_basis'],'height',info['coefficient_bits'],'stages',info['stages'],'CPU',cpu,flush=True)
if __name__=='__main__':main()
