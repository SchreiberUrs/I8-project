"""Measure dense single-worker products used solely to transfer an arithmetic schedule into a cost proxy."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from statistics import median
from time import perf_counter
import json
from B10_normal_trace import W
from flint import ctx,nmod_mat,fmpq_mat,fmpq
def main():
    ctx.threads=1;out={}
    for kind,sizes in [('prime',(128,256,384)),('rational',(32,64,96))]:
        rows=[]
        for n in sizes:
            mod=65537
            def make(k):
                nums=[(11+j*j+23*i*j+k*(i+3)*(j+7)+13*i*i)%251-125 for i in range(n) for j in range(n)]
                if kind=='prime':return nmod_mat(n,n,nums,mod)
                return fmpq_mat(n,n,[fmpq(x,2+(j*k)%11) for j,x in enumerate(nums)])
            a=make(3);b=make(7);z=a*b;t=[]
            reps=1
            while True:
                start=perf_counter()
                for _ in range(reps):v=a*b
                if perf_counter()-start>=0.12:break
                reps*=2
            for _ in range(5):
                tic=perf_counter()
                for _ in range(reps):v=a*b
                t.append((perf_counter()-tic)/reps)
            assert v==z
            rows.append(dict(n=n,timing_repetitions=reps,median_single_thread_seconds=median(t),
                  seconds_per_cubic_unit=median(t)/n**3,entry00=str(z[0,0])))
        out[kind]=rows
    dest=W/'B10-heat-rates.json'
    out['units']='one host process, single FLINT thread; small coefficients; cubic work proxy, excluding data transfer'
    out['script_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    dest.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print([(k,[(r['n'],r['seconds_per_cubic_unit']) for r in v]) for k,v in out.items() if isinstance(v,list)],
             sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

