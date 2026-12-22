"""World-index Pauli data and background vielbein derivatives with two open metric slots.

The two external spinors and the physical derivative index are held in the same
flat index convention as the released CJS lab. All polynomials use four times
each of the two null metrics, the neutral traceless metric and each open variation.
"""
from functools import cache
from hashlib import sha256
from io import BytesIO
from itertools import combinations,combinations_with_replacement,product
from math import comb
from pathlib import Path
from time import perf_counter
import argparse
import gzip
import json
import struct
import numpy as np
from B18_flags import WORK,publish

AW=WORK.parents[1]/'two-loop-A/work'
DUAL=(5,6,7,8,9,0,1,2,3,4,10)
ETA=np.eye(11,dtype=np.int64)[list(DUAL)]
HIDX=list(combinations_with_replacement(range(11),2))
FIDX=list(combinations(range(11),4))
CIDX=list(combinations(range(11),3))
SIDX=list(combinations(range(4),2))
EX=[(i,j,k) for k in range(2) for j in range(3) for i in range(3)]
E2I={t:i for i,t in enumerate(EX)}
DEG=[sum(e) for e in EX]
DIVS=[[(a,b) for a,u in enumerate(EX) for b,v in enumerate(EX) if tuple(x+y for x,y in zip(u,v))==e] for e in EX]


def coeff(a,d,mode):
    return (-1)**d*comb(2*d,d) if mode=='inverse_frame' else (-4)**d


def background():
    u=np.eye(11,dtype=np.int64)[4];v=np.eye(11,dtype=np.int64)[9];z=np.eye(11,dtype=np.int64)[10]
    return [np.outer(u,u)@ETA,np.outer(v,v)@ETA,(np.outer(u,v)+np.outer(v,u)-2*np.outer(z,z))@ETA]


def universal():
    h=background()
    X=np.zeros((66,11,11),dtype=np.int64)
    for i,(a,b) in enumerate(HIDX):
        X[i,a,b]=X[i,b,a]=1
    # Direction in the endomorphism A is eta times a covariant metric variation.
    X=ETA@X
    P=[];D=[];DD=[]
    for ix,e in enumerate(EX):
        if ix==0:
            base=np.eye(11,dtype=np.int64)
        else:
            base=np.zeros((11,11),dtype=np.int64)
        back=[]
        for j,c in enumerate(e):
            if c:
                t=list(e);t[j]-=1;back.append((j,E2I[tuple(t)]))
        for j,k in back:base+=h[j]@P[k]
        first=X@base
        for j,k in back:first+=h[j]@D[k]
        second=X[:,None]@first[None,:]
        second=second+second.swapaxes(0,1)
        for j,k in back:second+=h[j]@DD[k]
        P.append(base);D.append(first);DD.append(second)
    powers=[P,D,DD]
    # Formal density sqrt((1+4c)^2-16ab)*sqrt(1-8c), c^2=0.
    vol=[0]*18
    for e,c in [((0,0,0),1),((1,1,0),-8),((2,2,0),-32),((1,1,1),64),((2,2,1),512)]:
        vol[E2I[e]]=c
    inv=[(-4)**DEG[i]*y for i,y in enumerate(P)]
    gx=[g@X for g in inv]
    tr=[np.trace(t,axis1=1,axis2=2) for t in gx]
    one=[2*sum(vol[a]*tr[b] for a,b in ds) for ds in DIVS]
    core=[]
    for ds in DIVS:
        term=np.zeros((66,66),dtype=np.int64)
        for a,b in ds:
            t1=np.outer(tr[a],tr[b])
            t2=gx[a].reshape(66,121)@gx[b].transpose(0,2,1).reshape(66,121).T
            term+=4*(t1-2*t2)
        core.append(term)
    two=[sum(vol[a]*core[b] for a,b in ds) for ds in DIVS]
    pols=[];ids={}
    def ident(vec):
        tpl=tuple(map(int,vec))
        if tpl not in ids:
            ids[tpl]=len(pols);pols.append(tpl)
        return ids[tpl]
    ident([0]*18);ident([1]+[0]*17)
    rows=[[[] for j in range(3)] for i in range(12)]
    for order,tab in enumerate(powers):
        for i in range(11):
            allpol=np.stack([(-1)**(DEG[k]+order)*comb(2*(DEG[k]+order),DEG[k]+order)*mat[...,i]
                             for k,mat in enumerate(tab)],axis=-1)
            for coord in zip(*np.nonzero(np.any(allpol,axis=-1))):
                if order==2 and coord[0]>coord[1]:continue
                poly=ident(allpol[coord])
                terms=tuple(map(int,coord))
                idx=terms[-1];ls=terms[:-1]+(-1,)*2
                rows[i][order].append((idx,ls[0],ls[1],poly))
    for o,tab in enumerate((vol,one,two)):
        ar=np.stack(tab,axis=-1)
        for ix in ([()] if o==0 else zip(*np.nonzero(np.any(ar,axis=-1)))):
            if o==2 and ix[0]>ix[1]:continue
            ls=tuple(map(int,ix))+(-1,)*2
            rows[11][o].append((0,ls[0],ls[1],ident(ar[ix])))
    b=BytesIO();b.write(struct.pack('<i',len(pols)))
    b.write(np.array(pols,dtype='<i8').tobytes())
    for row in rows:
        for slot in row:
            b.write(struct.pack('<i',len(slot)));b.write(np.array(slot,dtype='<i4').tobytes())
    return b.getvalue(),dict(unique_polynomials=len(pols),entries_by_derivative=[sum(len(s[j]) for s in rows) for j in range(3)],
                             maximum_individual_coefficient=max(abs(x) for p in pols for x in p))


def sign(a,b):
    return -1 if sum((b&((1<<i)-1)).bit_count() for i in range(11) if a>>i&1)%2 else 1


def gammas():
    g=np.zeros((11,32,32),dtype=np.int64)
    for i in range(5):
        for s in range(32):
            v=(-1)**(s% (1<<i)).bit_count()
            if s>>i&1:g[i,s^(1<<i),s]=2*v
            else:g[i+5,s^(1<<i),s]=v
    g[10]=np.diag([(-1)**s.bit_count() for s in range(32)])
    return g


def make_fixture(rank):
    name='A0021-pauli-volume' if rank==4 else 'A0021-spin-paths-rank8'
    f=json.loads((AW/(name+'.json')).read_bytes())['fixture']
    spin=np.array([x[1] for x in f['vector_spinors']],dtype=np.int64)
    vs=np.array([x[0] for x in f['vector_spinors']],dtype=np.int64)
    g=gammas();bil=np.zeros((32,32),dtype=np.int64)
    for s in range(32):
        k=s.bit_count()
        bil[s,31^s]=(-1)**(k*(k+1)//2)*sign(s,31^s)
    assert np.array_equal(bil,-bil.T)
    for p,b,chi in zip(f['momenta'][5:],vs,spin):
        assert not np.any(sum(t*m for t,m in zip(p,g))@chi)
        assert not np.any(sum(t*m for t,m in zip(b,g))@chi)
    @cache
    def blade(mask):
        if not mask:return np.eye(32,dtype=np.int64)
        bit=mask&-mask;i=bit.bit_length()-1;j=DUAL[i];other=mask^bit
        v=g[i]@blade(other)
        if other>>j&1:v-=(-1)**(other% (1<<j)).bit_count()*blade(other^(1<<j))
        return v
    @cache
    def B(mask):
        c=spin@bil@blade(mask)@spin.T
        return np.array([c[a,b] for a,b in SIDX])
    P=np.zeros((6,11,11,len(FIDX)),dtype=np.int64)
    for k,inds in enumerate(FIDX):
        fmask=sum(1<<x for x in inds)
        for a,b in combinations(range(11),2):
            l=1<<a;r=1<<b;da=1<<DUAL[a];db=1<<DUAL[b]
            val=np.zeros(6,dtype=np.int64)
            if not fmask&(l|r):
                val+=sign(l,fmask)*sign(l|fmask,r)*B(fmask|l|r)
            if fmask&da and fmask&db:
                val+=(-1)**((fmask%(da)).bit_count()+((fmask^da)%db).bit_count())*B(fmask^da^db)
            P[:,a,b,k]=val;P[:,b,a,k]=-val
    # Zero-metric charge contraction, independent of differentiated kernels.
    idx={I:k for k,I in enumerate(FIDX)}
    src=[]
    for si,(i,j) in enumerate(SIDX):
        z=np.einsum('a,b,abf->f',vs[i],vs[j],P[si])
        src.append([0 if 4 in I else (-1)**sum(x<4 for x in I)*int(z[idx[tuple(sorted((4,)+I))]]) for I in CIDX])
    def cp(x,y):
        value=0
        for z,ids in zip(x,CIDX):
            dd=[DUAL[i] for i in ids];sg=(-1)**sum(u>v for i,u in enumerate(dd) for v in dd[i+1:])
            value+=z*sg*y[CIDX.index(tuple(sorted(dd)))]
        return value
    pair_sums=[cp(src[i],src[5-i]) for i in range(3)]
    if rank==4:
        old=json.loads((AW/'A0021-pauli-volume.json').read_bytes())['fermion_pairing_sources']
        assert [4*x for x in pair_sums]==list(map(int,old.values()))
    data=np.asarray(vs,dtype='<i4').tobytes()+np.asarray(P,dtype='<i4').tobytes()
    assert int(abs(P).max())<2**31
    return data,{'rank':rank,'max_flat_component':int(abs(P).max()),'flat_u_contractions':pair_sums,'spin_pairs':SIDX,
                  'file':name+'.json','momenta':f['momenta']}


def record(name,raw,verify):
    fn=WORK/name
    if verify:
        assert gzip.decompress(fn.read_bytes())==raw
    else:
        fn.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
    return sha256(raw).hexdigest()


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');o=p.parse_args()
    st=perf_counter();raw,log=universal();log['payload_sha256']=record('B19-pauli-background.bin.gz',raw,o.verify)
    r={'universal':log,'fixtures':[]}
    for rank in (4,8):
        raw,doc=make_fixture(rank);doc['payload_sha256']=record(f'B19-pauli-flat-{rank}.bin.gz',raw,o.verify);r['fixtures'].append(doc)
    publish('B19-pauli-inputs.json',r,o.verify);print(log,round(perf_counter()-st,3),flush=True)

