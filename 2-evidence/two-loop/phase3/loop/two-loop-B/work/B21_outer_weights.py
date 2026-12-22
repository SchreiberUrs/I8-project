"""Build executable exact integrated tensor weights for every orientation and boson allocation."""
import argparse
from io import BytesIO
from math import gcd
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_three_periods import weights,raw_maps
from B21_mixed_inputs import INT,integer
from B21_kernels import save
from B21_hessian import subsets

OUT=WORK/'B21-outer-weights.bin.gz'


def store(f,row,den):
    div=gcd(den,*row.values());integer(f,den//div)
    z=[(i,v//div) for i,v in row.items() if v];f.write(INT.pack(len(z)))
    for i,v in z:f.write(INT.pack(i));integer(f,v)
    return len(z)


def main(verify):
    tic=perf_counter();ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta']
    sites=[[sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]
    f=BytesIO();stats=[0,0];jobs=0
    for v in range(1,128):
        controls()
        P=tuple(-x for x in sites[v])
        for m in subsets(127^v):
            b=127^v^m
            for j in (0,1):
                p=tuple(x+y for x,y in zip(ps[7+j],sites[(m,b)[j]]))
                assert all(p[i]==P[i]==0 for i in (2,4,7,9,10))
                for a,mode in enumerate(('M','C')):
                    w,d=weights(p,P,mode)
                    stats[a]+=store(f,w,d)
            jobs+=1
    data=f.getvalue();save(OUT,data,verify)
    res=dict(payload_SHA256=sha256(data).hexdigest(),allocations=jobs,integrated_nonzero_weights_by_sector=stats,
             order='Pure boson subset 1..127, increasing submask on spinor 7, then first spinor 7 and 8, then Maxwell and CS. Local shift of last three-form momentum is minus the pure subset momentum. All moments include the scalar short covariance; relative CJS factors and 1/81 have yet to be applied.')
    print(record('outer-weights',res,verify),flush=True)
    timing('outer-weights',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
