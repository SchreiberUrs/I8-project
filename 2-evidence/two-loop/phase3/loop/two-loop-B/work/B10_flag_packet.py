"""All-angle, all-radial open neutral CJS kernels in sparse direction-independent tensor coefficients."""
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
from struct import pack
from time import perf_counter
from zipfile import ZipFile
import argparse,gzip,json
import numpy as np
from B10_neutral_fixture import W,PACK,SEP,D2,boson,ch,ff,rawN,pmat
from B10_canonical_fp import U,V
from B10_fifth_probe import fixture as forms
from scipy.sparse import eye

ZERO=(0,)*5
MARK=[tuple(int(i==j) for i in range(5)) for j in range(5)]
ENTRY=np.dtype([('row','<u2'),('col','<u2'),('value','<i8')])
def source(row):
    with ZipFile(PACK) as z:H=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:wt=json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']
    assert int(wt[row])
    return H,forms(H,fx[row][2][:8])
def cmat(X):
    y=X.tocsr();y.eliminate_zeros();y.sort_indices()
    m=int(np.max(np.abs(y.data),initial=0))
    return (y,m)
def add_safe(A,B):
    X,x=A;Y,y=B
    assert x+y<2**62
    return cmat(X+Y)
def product(A,B):
    x,m=A;y,n=B
    if not m or not n:return None
    # The left operator is small. Its exact row-sum upper bound ensures every
    # int64 product and accumulation is safe, including cancellations.
    r=int(np.max(np.asarray(abs(x).sum(axis=1)),initial=0))
    assert r*n<2**62,(r,n)
    ans=cmat(x@y)
    return ans if ans[1] else None
def encode(sw,z,P):
    sw.write(bytes([len(z),*z]));sw.write(pack('<H',len(P)));nz=0
    for (degree,ex),(B,_) in sorted(P.items()):
        co=B.tocoo();buf=np.empty(co.nnz,dtype=ENTRY);buf['row']=co.row;buf['col']=co.col;buf['value']=co.data
        sw.write(bytes((degree,)+ex));sw.write(pack('<I',co.nnz));sw.write(buf.tobytes());nz+=co.nnz
    return nz
def sector(spec,row,H,F):
    n={'RS':352,'boson':231}[spec];cap={'RS':1,'boson':2}[spec];w0=eye(n,format='csr',dtype=np.int64)
    if spec=='RS':
        p=[pmat(f) for f in F];k=rawN(V);u=rawN(U)
        base=[k@f for f in p];up=[u@f for f in p]
    else:
        base=[-boson(f,V) for f in F];up=[-boson(f,U) for f in F]
        own=[ch(du) for du in up]
        basis=[tuple(int(i==j) for i in range(11)) for j in range(4)]
        hard=[[boson(f,d) for d in basis] for f in F]
        selfshift=[ch(boson(f,tuple(h)+(0,)*6)) for f,h in zip(F,H)]
        quadratic={((1<<i)|(1<<j)):cmat(-36*ff(F[i],F[j])) for i,j in combinations(range(8),2)}
    @cache
    def linear(i,S):
        g=[sum(H[j][r] for j in range(8) if S>>j&1) for r in range(4)]
        curr=[a+b for a,b in zip(g,H[i])]
        ops=[(0,ZERO,base[i]),(0,MARK[0],up[i])]
        if spec=='RS':
            B=rawN(tuple(curr)+(0,)*7)@p[i]
            ops.append((1,ZERO,B))
            ops.extend((1,MARK[r+1],t*up[i]) for r,t in enumerate(curr) if t)
        else:
            B=-selfshift[i].copy()
            for r,t in enumerate(g):
                if t:B-=t*hard[i][r]
            ops.append((1,ZERO,B))
            for r,t in enumerate(g):
                A=t*up[i]+H[i][r]*own[i]
                ops.append((1,MARK[r+1],A))
        return [(s,e,X) for s,e,M in ops if (X:=cmat(M))[1]]
    def left(P,ops):
        out={}
        for (h,a),B in P.items():
            for g,e,X in ops:
                v=tuple(x+y for x,y in zip(a,e))
                if sum(v)>cap:continue
                key=(g+h,v);Z=product(X,B)
                if Z is not None:out[key]=add_safe(out[key],Z) if key in out else Z
        return {k:v for k,v in out.items() if v[1]}
    paths=[0]*5;entries=[0]*5;monos=[0]*5;computed=[0]*5;maxabs=0
    dst=W/f'B10-flags-{spec}-{row}.bin.gz'
    with dst.open('wb') as raw,gzip.GzipFile(filename='',fileobj=raw,mode='wb',compresslevel=5,mtime=0) as sw:
        sw.write(b'B10FLAG1');sw.write(pack('<HH',n,row))
        def route(mask,flag,P):
            nonlocal maxabs
            r=mask.bit_count()
            if flag:
                entries[r]+=encode(sw,flag,P);paths[r]+=1;monos[r]+=len(P)
                maxabs=max(maxabs,max(y for _,y in P.values()))
            if r==4:return
            free=[i for i in range(8) if not mask>>i&1]
            for i in free:
                z=1<<i;computed[r+1]+=1
                Q=left(P,linear(i,mask))
                if Q:route(mask|z,flag+(z,),Q)
            if spec=='boson' and r<=2:
                for i,j in combinations(free,2):
                    z=(1<<i)|(1<<j);computed[r+2]+=1;T=quadratic[z]
                    if T[1]:
                        Q=left(P,[(0,ZERO,T)])
                        if Q:route(mask|z,flag+(z,),Q)
        route(0,(),{(0,ZERO):(w0,1)})
    return dict(file=dst.name,sha256=sha256(dst.read_bytes()).hexdigest(),compressed_bytes=dst.stat().st_size,
      nonzero_flags_by_flux_degree=paths,attempted_extensions_by_flux_degree=computed,
      stored_sparse_matrices_by_flux_degree=monos,stored_integer_entries_by_flux_degree=entries,maximum_absolute_integer=maxabs)
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--row',type=int,default=0);args=ap.parse_args()
    tt=perf_counter();H,F=source(args.row);data={}
    for spec in ('RS','boson'):
        t=perf_counter();data[spec]=sector(spec,args.row,H,F)
        d=data[spec];print(spec,d['nonzero_flags_by_flux_degree'],d['stored_integer_entries_by_flux_degree'],d['compressed_bytes'],round(perf_counter()-t,2),flush=True)
    dst=W/f'B10-flag-packet-{args.row}.json';src=(Path(__file__),W/'B10-moving-frame.json',W/'B10-canonical-inverse.json',PACK,SEP,D2)
    dst.write_text(json.dumps(dict(row=args.row,field_directions=['a','ell1','ell2','ell3','ell4'],results=data,
      denominators='at each accumulated block I, D_I=d+2*z*ell_I, with one free scalar denominator per block',
      coefficient='after multiplying by unit^r/(b*z)^r and by all flag denominators, use z^height times the marked monomial',
      static_canonical_units={'boson':18,'RS':324},inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(round(perf_counter()-tt,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
