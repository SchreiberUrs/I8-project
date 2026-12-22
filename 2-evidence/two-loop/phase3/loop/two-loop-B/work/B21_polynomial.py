"""Compile the full three-momentum polynomial of the seven-mark/two-Pauli marked path."""
import argparse
import gzip
from io import BytesIO
from itertools import combinations_with_replacement
import os
from pathlib import Path
import struct
import subprocess
from B21_common import WORK,controls,record,timing,sha256,perf_counter,process_time
from B21_kernels import EYE,forms,save,free,dC
from B19_scratch import scratch
import numpy as np

PAIRS=list(combinations_with_replacement(range(11),2))
SPIN=WORK/'B21-spin-kernels.bin.gz'
DENS=WORK/'B21-full-density.txt.gz'
MAP=WORK/'B21-coordinate-maps.bin.gz'
COEF=WORK/'B21-path-polynomial.txt.gz'


def maps(verify):
    deriv=[dC(x) for x in EYE];Ts=forms();buf=BytesIO();sizes=[]
    for T in Ts:
        control=[]
        pack=[[] for i in range(330)]
        for z,(a,b) in enumerate(PAIRS):
            N=deriv[a]@T@deriv[b].T
            if a!=b:N=N+N.T
            N.eliminate_zeros()
            rows=N.tocoo()
            for i,j,v in zip(rows.row,rows.col,rows.data):
                pack[int(i)].append((int(j),z,int(v)))
            control.append(N.nnz)
        for row in pack:
            buf.write(struct.pack('<i',len(row)))
            for i,j,v in row:buf.write(struct.pack('<iii',i,j,v))
        sizes.append(control)
    save(MAP,buf.getvalue(),verify)
    return sizes


def rows(data):
    return [tuple(map(int,v.split())) for v in data.splitlines() if v]


def test_expansion(coef):
    D=[tuple(map(int,v.split())) for v in gzip.decompress(DENS.read_bytes()).decode().splitlines()[1:]]
    E=np.frombuffer(gzip.decompress(SPIN.read_bytes()),dtype='<i8').reshape(11,330,330)
    Ts=forms();rng=np.random.default_rng(10513);out=[]
    for seed in range(3):
        x,y,r=rng.integers(-1,2,(3,11),dtype=np.int64)
        ux=[int(x[i])*int(x[j]) for i,j in PAIRS];uy=[int(y[i])*int(y[j]) for i,j in PAIRS]
        expected=[[0]*2 for _ in range(4)]
        for t,o,i,j,l,cf in coef:expected[t][o]+=cf*ux[i]*uy[j]*int(r[l])
        dy=dC(y);B=(dy@Ts[0]@dy.T).toarray()
        N=np.tensordot(r,E,axes=1)
        measured=[]
        for ix,T in enumerate(Ts):
            dx=dC(x);A=(dx@T@dx.T).tocsr();q=[]
            for order,M in enumerate((N,N.T)):
                L=A@M
                assert np.max(np.asarray(abs(A).sum(axis=1)))*int(np.max(abs(M)))<2**62
                assert int(np.max(abs(L)))*int(np.max(np.sum(abs(B),axis=0)))<2**62
                all_values=L@B
                value=sum(cf*int(all_values[i,j]) for i,j,cf in D)
                assert value==expected[ix][order],(seed,ix,order)
                q.append(str(value))
            measured.append(q)
        out.append(dict(x=x.tolist(),y=y.tolist(),r=r.tolist(),coefficients=measured))
    return out


def main(verify):
    controls();start,cpu=perf_counter(),process_time()
    ms=maps(verify);t1=perf_counter()
    compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    with scratch('check-native-') as temp:
        out=temp/'B21-polynomial.txt';exe=temp/'B21Polynomial.exe'
        env={**os.environ,'TEMP':str(temp),'TMP':str(temp)}
        subprocess.run([compiler,'/nologo','/optimize+','/r:System.Numerics.dll','/out:'+str(exe),str(WORK/'B21Polynomial.cs')],env=env,cwd=WORK,check=True)
        tc=perf_counter()
        subprocess.run([exe,SPIN,DENS,MAP,out],cwd=WORK,env=env,check=True)
        t2=perf_counter();data=out.read_bytes().replace(b'\r\n',b'\n')
    cf=rows(data);tests=test_expansion(cf);t3=perf_counter()
    save(COEF,data,verify)
    counts=[[sum(v==i and o==j for v,o,*_ in cf) for j in (0,1)] for i in range(4)]
    assert all(min(row)>0 for row in counts)
    out=dict(wedge_coordinate_maps_nonzeros=[sum(v) for v in ms],matrix_nonzeros_by_coordinate_pair=ms,
        full_density_entries=1164,coefficient_slots_per_axis_per_spin_order=66**2*11,nonzeros_by_axis_and_order=counts,
        complete_polynomial_sha256=sha256(data).hexdigest(),independent_arbitrary_momentum_substitutions=tests,
        definition='For one marked three-form line the actual open polynomial is tr(D d(x) T d(x)^t M_i N(r) M_j^t d(y) C d(y)^t). C is the full three-form propagator metric. T runs over C, occupied z,z, symmetric occupied 2n,z, and occupied 2n,2n. Both external orders are retained. The factors 81 and the common four-form-density denominator are stripped.')
    print(record('path-polynomial',out,verify),counts,flush=True)
    timing('path-polynomial',dict(coordinate_maps_seconds=t1-start,compile_seconds=tc-t1,native_sew_seconds=t2-tc,
        independent_controls_seconds=t3-t2,elapsed_seconds=perf_counter()-start,python_process_seconds=process_time()-cpu),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true')
    main(p.parse_args().verify)

