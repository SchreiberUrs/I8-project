"""Check the open mixed Hessian by direct exterior minors and polarized action derivatives."""
import argparse
from functools import cache
from random import Random
import gzip
from struct import Struct
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_frame import base,geometry
from B21_hessian import subsets
from B21_kernels import C4,IDX
from B21_mixed import OPEN
from B21_mixed_inputs import framed
from A0022_boson_tree import exterior,accum
from A0012_physical_kernels import pauli_templates,csr
from flint import fmpq
import numpy as np

I=Struct('<i')


def read_int(f):
    return int.from_bytes(f.read(I.unpack(f.read(4))[0]),'little',signed=True)


def samples():
    wanted={0,1,2,16,32,64,19,35,66,91,117,127};cases=[];rng=Random(2181)
    with gzip.open(OPEN,'rb') as f:
        for j in (0,1):
            for m in range(128):
                den=read_int(f);raw=[]
                for i in range(330):
                    count=I.unpack(f.read(4))[0]
                    for n in range(count):
                        c=I.unpack(f.read(4))[0];v=read_int(f)
                        if m in wanted:raw.append((i,c,v))
                if m in wanted:
                    r,c=rng.randrange(330),rng.randrange(352);known=next((v for i,k,v in raw if (i,k)==(r,c)),0)
                    for i,k,v in (rng.sample(raw,min(2,len(raw)))+[(r,c,known)]):
                        cases.append((j,m,i,k,fmpq(v,den)))
        assert not f.read(1)
    return cases


def external_form(frame,b,limit):
    # Construct each column of wedge^4 B as the exterior product of four independently transformed vectors.
    vals={m:({0:fmpq(1)} if not m else {}) for m in subsets(limit)}
    for ax in C4[b]:
        trans={m:{1<<i:frame.B[m][i,ax] for i in range(11) if frame.B[m][i,ax]} for m in subsets(limit)}
        new={}
        for m in subsets(limit):
            z={}
            for s in subsets(m):
                if vals[s] and trans[m^s]:accum(z,exterior(vals[s],trans[m^s]))
            new[m]=z
        vals=new
    return vals


def main(verify):
    controls();tic=perf_counter();sample=samples();bg=base();frame=geometry(bg)
    cur=json.loads((WORK/'B21-fermion-trees.json').read_bytes())['cases']
    # Compute transformed physical field from coordinate currents, including every proper tree.
    W=[]
    for j in (0,1):
        wave=[{i:fmpq(v) for i,v in cur[j]['currents'][str(m)]} for m in range(127)]+[{}]
        W.append(wave)
    @cache
    def external(j,m):
        z={}
        for s in subsets(m):
            for a,v in W[j][m^s].items():
                row,spin=divmod(a,32)
                for i in range(11):
                    q=frame.B[s][i,row]
                    if q:
                        ix=32*i+spin;z[ix]=z.get(ix,0)+q*v
        return {i:v for i,v in z.items() if v}
    _,fs,aa,bb,w=pauli_templates()
    table=csr(352*fs+bb,aa,w,(330*352,352))
    @cache
    def pairs(form,spin):
        ix=352*form+spin;lo,hi=table.indptr[ix:ix+2]
        return list(zip(map(int,table.indices[lo:hi]),map(int,table.data[lo:hi])))
    out=[]
    for j,m,blade,xi,expected in sample:
        controls();f=external_form(frame,blade,m)
        d={}
        for s in subsets(m):
            z={}
            for u in subsets(s):
                if bg.V[u] and f[s^u]:accum(z,f[s^u],bg.V[u])
            d[s]=[(IDX[a],v) for a,v in z.items() if v]
        val=fmpq(0);vr,sp=divmod(xi,32)
        for s in subsets(m):
            for a in subsets(m^s):
                u=m^s^a;phys=external(j,a)
                if not d[s] or not phys:continue
                for vi in range(11):
                    B=frame.B[u][vi,vr]
                    if not B:continue
                    for h,F in d[s]:
                        val+=B*F*sum((w*phys.get(key,0) for key,w in pairs(h,32*vi+sp)),fmpq(0))
        assert val==expected,(j,m,blade,xi,val,expected)
        out.append([j,m,blade,xi,str(val)])
    res=dict(checks=out,nonzero_checks=sum(v[-1]!='0' for v in out),
             method='Independent Cartesian derivative of V times the flat Pauli trilinear at four separate transformed vector legs, one coordinate perturbiner spinor and one free virtual spinor column. Uses explicit four-vector exterior products, separate density, and the original A12 bilinear; no stored mixed frame or mixed Pauli matrices enter the expected value.')
    print(record('mixed-switch-check',res,verify),len(sample),res['nonzero_checks'],flush=True)
    timing('mixed-switch-check',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
