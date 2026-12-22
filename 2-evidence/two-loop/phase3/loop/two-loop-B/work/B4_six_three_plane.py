"""Necessary three-plane compatibility for general six-point Ward principal parts.

Compute over the split prime 1009. Every rank of a test is used as a lower
bound only. For finite-dimensional kernel bases a separate characteristic-zero
Weyl dimension certifies the reduction. All matrices act on exterior powers.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations, product
from math import comb
from pathlib import Path
import json,sys
import numpy as np
from B4_six_spherical import ROOT,spherical
sys.path.insert(0,str(ROOT))
import geometric_trace_map as M
import geometric_flag_basis as F
from forward_clifford import T

P=1009
I=next(x for x in range(P) if (x*x+1)%P==0)

def apply_op(mask,ops):
    ans=Counter()
    for moves,w in ops:
        m=mask
        for idx,create in moves:
            if bool(m & 1<<idx)==create:break
            if (m% (1<<idx)).bit_count()%2:w=-w
            m^=1<<idx
        else:ans[m]+=w
    return {k:int(v)%P for k,v in ans.items() if v%P}

def endos(terms):
    return [(((a,False),(b,True)),int(q)) for a,b,q in terms]

def linear_image(v,ops):
    ans=Counter()
    for k,w in v.items():
        for m,z in apply_op(k,ops).items():ans[m]+=w*z
    return {k:int(v)%P for k,v in ans.items() if v%P}

def matrix(vs):
    masks=sorted(set().union(*(v.keys() for v in vs)))
    return np.array([[v.get(m,0) for v in vs] for m in masks],dtype=np.int64).reshape(len(masks),len(vs))

def kernels(a):
    r,piv,_=M.rr(a,P)
    free=[i for i in range(a.shape[1]) if i not in piv]
    N=np.zeros((a.shape[1],len(free)),dtype=np.int64)
    N[free]=np.eye(len(free),dtype=np.int64)
    N[piv]=-r[:,free]%P
    assert not np.any(a@N%P)
    return N

def glraise(h):
    return endos([(s+h+1,s+h,1) for s in (0,8)]
               +[(s+4+h,s+4+h+1,-1) for s in (0,8)])
UP=endos([(i+8,i,1) for i in range(8)])
DOWN=endos([(i,i+8,1) for i in range(8)])

def highest(a,b):
    masks=[]
    for i,j in product(combinations(range(8),a),combinations(range(8),b)):
        ns=Counter(i+j)
        if len({ns[k]-ns[k+4] for k in range(4)})==1:
            masks.append(sum(1<<k for k in i)+sum(1<<(k+8) for k in j))
    mats=[]
    for op in [glraise(i) for i in range(3)]+[UP]:
        mats.append(matrix([apply_op(m,op) for m in masks]))
    ker=kernels(np.vstack(mats))
    assert ker.shape[1]==sum(spherical(a,b,l) for l in range(9))
    return [{k:int(x) for k,x in zip(masks,row) if x} for row in ker.T]

def spinops():
    pairs=[(a,b,int(T[1,a,b])) for a,b in combinations(range(8),2) if T[1,a,b]]
    C=np.zeros((8,8),dtype=np.int64)
    for i,(a,b,t) in enumerate(pairs):
        C[a,i]=C[a,i+4]=1
        C[b,i]=I*t
        C[b,i+4]=-I*t
    r,_,_=M.rr(np.column_stack((C,np.eye(8,dtype=np.int64))),P)
    D=r[:,8:]
    assert np.array_equal(D@C%P,np.eye(8,dtype=np.int64))
    X=D@T[1]@T[2]@C%P
    terms=endos([(s+j,s+i,int(X[i,j])) for i,j in zip(*np.nonzero(X)) for s in (0,8)])
    cre=D@T[1]@D.T%P
    ann=C.T@T[1]@C%P
    G=[(((j+8,True),(i,True)),int(cre[i,j])) for i,j in zip(*np.nonzero(cre))]
    G.extend([(((i,False),(j+8,False)),int(ann[i,j])) for i,j in zip(*np.nonzero(ann))])
    return terms,G

def scalar_components(rec,f):
    a,b,n=rec['a'],rec['b'],rec['n']
    s,x,y,u2,u4=M.frame_data(f,P)
    k=a-b
    u=x[None,:]+np.arange(k+1)[:,None]*y[None,:]
    ws={2:u2[None,:],3:u%P,4:u4[None,:]}
    poly=[]
    for tab in rec['tableaux']:
        t=tuple(map(tuple,tab))
        z=F.sym_table(t,n)[None,:].astype(np.int64)
        for w in t:z=z*ws[len(w)][:,F.maps[w]]%P
        vs=z.sum(axis=1)%P
        if len(vs)==1:vs=np.repeat(vs,k+1)
        poly.append(M.vander(k,P)@vs%P)
    return np.array(poly).T

def fibre(recs):
    allwaves=[];blocks=[];col=0
    for rec in recs:
        a,b=rec['a'],rec['b'];k=a-b
        for i,v in enumerate(highest(a,b)):
            vs=[]
            for j in range(k+1):
                vs.append({m:z*pow(comb(k,j),-1,P)%P for m,z in v.items()})
                v={m:z*pow(j+1,-1,P)%P for m,z in linear_image(v,DOWN).items()}
            assert not v
            nr=len(rec['tableaux'])
            blocks.append((rec,len(allwaves),col))
            col+=nr
            allwaves.extend(vs)
    return allwaves,blocks,col

def run():
    data=json.loads((ROOT/'five-final-injection.json').read_bytes())
    recs=[r for r in data['records'] if r['j']==0]
    waves,blocks,n=fibre(recs)
    X,G=spinops()
    x=matrix([linear_image(v,X) for v in waves])
    g=matrix([linear_image(v,G) for v in waves])
    small=kernels(x)
    print("fibre",len(waves),"four-plane columns",n,"Spin7",small.shape[1],flush=True)
    assert small.shape[1]==30 and n==347
    gsmall=g@small%P
    assert len(M.rr(gsmall,P)[1])==23
    test=kernels(gsmall.T).T@g%P
    _,_,ids=M.rr(test,P)
    test=test[ids]
    frames=json.loads((ROOT/'four-flag-trace-certificate.json').read_bytes())['fixtures']
    mats=[]
    for f in frames:
        pol={ (r['a'],r['b']):scalar_components(r,f) for r in recs}
        mat=np.zeros((len(test),n),dtype=np.int64)
        for r,row,col in blocks:
            z=pol[r['a'],r['b']]
            mat[:,col:col+z.shape[1]]=test[:,row:row+len(z)]@z%P
        mats.append(mat)
    out=np.vstack(mats)
    _,cs,rs=M.rr(out,P)
    print("three-plane only: matrix",out.shape,"rank",len(cs),"remaining incl 96 low",n-len(cs),flush=True)
    return recs,blocks,test,out
if __name__=='__main__':run()
