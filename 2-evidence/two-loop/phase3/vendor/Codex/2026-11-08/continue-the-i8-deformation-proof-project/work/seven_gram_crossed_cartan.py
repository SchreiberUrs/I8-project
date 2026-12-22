"""Cartan projection of single-crossed and triple seven-wave contacts."""
from functools import cache
from itertools import combinations,permutations,product
from pathlib import Path
import json,random
import numpy as np
from seven_fiveplane_boundary import K,det,es,ts,emap,tmap
from seven_gram_two_triples import P,TYPES,fixture,OrbitValues
from geometric_trace_map import rr


@cache
def exterior_indices(h):
    comb=np.array(list(combinations(range(14),h)))
    bits=1<<comb
    masks=bits.sum(axis=1)
    return comb,masks,masks[:,None]^bits


def exterior_row(Z):
    prev=np.zeros(1<<14,dtype=np.int64);prev[0]=1
    for h,row in enumerate(Z,1):
        comb,masks,sub=exterior_indices(h)
        curr=np.zeros_like(prev)
        signs=(-1)**np.arange(h-1,-1,-1)
        curr[masks]=(prev[sub]*row[comb]*signs).sum(axis=1)%P
        prev=curr
    return prev


pm=np.array(list(permutations(range(7))))


@cache
def crossed_indices():
    a,e,b,f=pm[:,:4].T
    parts=[]
    for s,t in product(range(2),repeat=2):
        cols=np.array([2*a,2*a+1,2*e,2*e+1,2*b+s,2*f+t])
        sign=np.full(len(a),(-1)**(s+t))
        for i,j in combinations(range(6),2):
            sign*=np.sign(cols[j]-cols[i])
        mask=(1<<cols).sum(axis=0)
        parts.append((mask,sign,2*b+1-s,2*f+1-t))
    return parts


def crossed(L,Z):
    B=L.T@np.array(K.J4,dtype=np.int64)@L%P
    minors=exterior_row(Z)
    out=[]
    for d in (0,2,4):
        D=2*pm[:,d]
        val=np.zeros(len(pm),dtype=np.int64)
        for mask,sign,b,f in crossed_indices():
            val+=minors[mask]*sign*(B[b,D]*B[f,D+1]-B[b,D+1]*B[f,D])
        out.append(val%P)
    return np.array(out,dtype=np.int16)


def reduce(v,basis):
    v=v.copy()
    for key,row in sorted(basis.items()):
        if v[key]:v=(v-v[key]*row)%P
    nz=np.flatnonzero(v)
    if not len(nz):return False
    i=nz[0];basis[i]=v*pow(int(v[i]),-1,P)%P
    return True


def run():
    root=Path(__file__).parent
    prev=json.loads((root/'seven-gram-two-triples.json').read_text())
    data=[];C=[];seeds=[]
    for seed in range(7991,8400):
        v=fixture(seed,True)
        if v is None:continue
        m,t,L,Z=v
        data.append((m,t));C.append(crossed(L,Z));seeds.append(seed)
        if len(seeds)>=136:break
    tab=OrbitValues(*map(np.array,zip(*data)))
    C=np.stack(C,axis=1)
    tvals=np.array([t for m,t in data])
    TT=np.array([tvals[:,tmap[:,i]] for i in range(len(ts))],dtype=np.int16)
    patterns=[]
    cols=[tab.column(t,w) for t,w in prev['patterns']]
    basis={}
    assert all(reduce(v,basis) for v in cols)
    rng=random.Random(818221)
    for trial in range(2500):
        d=rng.randrange(3);I=rng.randrange(len(ts));w=rng.choices(range(21),k=3)
        v=C[d].astype(np.int64)*TT[I]%P
        for i in w:v=v*tab.M[i]%P
        value=v.sum(axis=1)%P
        if reduce(value,basis):
            cols.append(value);patterns.append((d,I,w))
            if len(cols)%10==0:print('rank',len(cols),'trial',trial,flush=True)
        if len(cols)>=126:break
    mat=np.array(cols).T
    _,ix,rows=rr(mat,P)
    minor=det(mat[rows][:,ix])
    print('rank',len(ix),'minor',minor,'trials',trial+1,flush=True)
    (root/'seven-gram-crossed-cartan.json').write_text(json.dumps(dict(
        seeds=seeds,patterns=patterns,matrix=mat.tolist(),rows=list(map(int,rows)),
        cols=list(map(int,ix)),minor=int(minor),trials=trial+1)))


if __name__=='__main__':
    run()
