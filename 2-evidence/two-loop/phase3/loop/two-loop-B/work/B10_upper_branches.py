"""Evaluate the neutral Green matrices at on-shell charged momenta and compare to the archived physical upper currents."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from struct import unpack
from time import perf_counter
from zipfile import ZipFile
import gzip,json
import numpy as np
from B10_flag_packet import W,ENTRY,source,PACK
from B10_canonical_physical import tensor_frame
from B10_neutral_fixture import dot
from B10_canonical_fp import U
from B10_neutral_inverse import H as SYM,M3
from B10_normal_trace import fmpq_mat,fmpq
A=W.parents[1]/'two-loop-A/work'
def read_packet(spec,row):
    path=W/f'B10-flags-{spec}-{row}.bin.gz'
    with gzip.open(path,'rb') as f:
        assert f.read(8)==b'B10FLAG1'
        n,j=unpack('<HH',f.read(4));assert j==row
        while R:=f.read(1):
            blocks=tuple(f.read(R[0]));count,=unpack('<H',f.read(2));items=[]
            for _ in range(count):
                sig=tuple(f.read(6));nn,=unpack('<I',f.read(4));v=np.frombuffer(f.read(nn*12),dtype=ENTRY)
                if sig[1]==0:items.append((sig,(n*v['row'].astype(np.int64)+v['col']).tolist(),v['value'].tolist()))
            yield blocks,items
def payload(rows,packpath):
    out={v:{} for v in rows};maxdeg=Counter();hist=Counter();n=0
    with gzip.open(packpath,'rb') as f:
        for line in f:
            j,o,a,coef,b,s=json.loads(line);n+=1
            for m,v in b+s:
                maxdeg[v[0]]=max(maxdeg[v[0]],m.bit_count());hist[v[0],m.bit_count()]+=1
            if j in out:out[j][o,a]=(b,s)
    assert n==1848 and maxdeg=={'H':4,'C':4,'S':1}
    return out,dict(maxdeg),{str(k):v for k,v in sorted(hist.items())}
def decode(source,spec):
    result={}
    for m,(tag,c,pol) in source:
        z=result.setdefault(m,{})
        for idx,v in pol:
            j=idx if tag=='S' else 66+M3.index(idx) if tag=='C' else SYM.index(divmod(idx,11))
            z[j]=Q(c)*v
    return result
def finite(row,spec,H,bigmom,records):
    ns=spec=='RS';n=352 if ns else 231;unit=324 if ns else 18;z=22
    ell=[q[5:9] for q in bigmom];boost=[dot(q,U) for q in bigmom]
    assert all(not dot(q,q) for q in bigmom)
    hdot=[[sum(x*y for x,y in zip(h,e)) for h in H] for e in ell]
    D=[{m:2*z*sum(a[i] for i in range(8) if m>>i&1) for m in range(1,255)} for a in hdot]
    assert all(all(v.values()) for v in D)
    full=[defaultdict(dict),defaultdict(dict)];den=[{},{}]
    for blocks,items in read_packet(spec,row):
        acc=[];m=0
        for b in blocks:m|=b;acc.append(m)
        subs=[i for i in range(1,m+1) if not i&~m];r=m.bit_count()
        for c,p in enumerate(bigmom):
            den[c][m]=unit**r*prod(D[c][j] for j in subs)
            pre=boost[c]**r*z**r*prod(D[c][j] for j in subs if j not in acc);dest=full[c][m]
            for sig,keys,vals in items:
                scale=pre*z**sig[0]*prod(v**a for v,a in zip(ell[c],sig[2:]))
                if scale:
                    for k,v in zip(keys,vals):dest[k]=dest.get(k,0)+scale*v
    components=0;nonzero=0;counts=Counter();tested=0
    for c,p in enumerate(bigmom):
        ori=1-c if ns else c
        expect=[decode(records[ori,a][int(ns)],spec) for a in range(4)]
        T=fmpq_mat(tensor_frame(p)[int(ns)].toarray().tolist())
        v=T*fmpq_mat([[fmpq(str(data[0].get(i,0))) for data in expect] for i in range(n)])
        seeds=v.tolist();masks=[sum(1<<i for i in S) for r in range(1,5) for S in combinations(range(8),r)]
        values=[]
        for m in masks:
            Z=[[0]*4 for _ in range(n)];store=full[c].get(m,{})
            for idx,value in store.items():
                if value:
                    i,j=divmod(idx,n)
                    for ix,x in enumerate(seeds[j]):
                        if x:Z[i][ix]+=value*x
            values.extend(map(list,zip(*Z)))
        # A single division per subset can be postponed across the constant frame change.
        physical=fmpq_mat(values)*T.inv().transpose()
        matrix=physical.tolist()
        for ix,m in enumerate(masks):
            scale=den[c].get(m,1)
            for a in range(4):
                want=expect[a].get(m,{})
                got={i:Q(str(q))/scale for i,q in enumerate(matrix[4*ix+a]) if q}
                assert got==want,(row,spec,c,a,m,list(got.items())[:1],list(want.items())[:1])
                components+=len(got);nonzero+=bool(got);counts[m.bit_count()]+=bool(got);tested+=1
        for a in range(4):
            assert all(m.bit_count()<=4 for m in expect[a])
            tested+=sum(1 for m in range(1,255) if m.bit_count()>4)
    return dict(complete_charged_subset_values=tested,nonzero_subsets=nonzero,
       exact_nonzero_field_components=components,nonzero_by_neutral_degree=dict(counts))
def main():
    tick=perf_counter();rows=(0,164,91);packpath=A/'A0012-upper-payload-231.jsonl.gz';records,deg,hist=payload(rows,packpath)
    with ZipFile(PACK) as f:H=json.loads(f.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    masses=(-5,6,-5,6,0)
    ps=[tuple(22*v for v in h)+tuple((1-2*i)*s for s in masses)+(0,) for i,h in enumerate(H[8:])]
    result={}
    for row in rows:
        out={}
        for sp in ('RS','boson'):
            out[sp]=finite(row,sp,H[:8],ps,records[row]);print(row,sp,out[sp],round(perf_counter()-tick,2),flush=True)
        result[str(row)]=out
    dst=W/'B10-upper-branches.json';src=(Path(__file__),W/'B10-neutral-library.json',W/'B10-moving-frame.json',W/'B10-flag-recheck.json',packpath,
       *(W/f'B10-flag-packet-{j}.json' for j in rows))
    dst.write_text(json.dumps(dict(results=result,all_1848_archived_maximum_neutral_degree=deg,archived_histogram=hist,
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

