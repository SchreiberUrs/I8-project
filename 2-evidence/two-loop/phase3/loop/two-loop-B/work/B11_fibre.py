"""Chiral inverse spin pairing and exact sparse exterior Fourier map in the 24-generator fibre."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from pathlib import Path
import json
import numpy as np
from B11_contacts import W,CHI,PAIRS,SLOTS
from B11_rotation import sgn,pair,VAC
BASIS=CHI/'work/angular-couplings/chiral-bases.json'
DB=json.loads(BASIS.read_bytes())
def add(d,k,v):
    if v:
        a=d.get(k,0)+v
        if a:d[k]=a
        elif k in d:del d[k]
def operators():
    ret=[]
    for s,t in ((0,0),(0,1),(1,1)):
        q={}
        for h in range(3):
            for a,b,z in ((h,h+3,1),(h+3,h,-1)):
                x,y=1<<(2*a+s),1<<(2*b+t)
                add(q,x|y,z*sgn(x,y))
        ret.extend(((q,0),(q,1)))
    return ret
OPS=operators()
def act(j,v):
    q,down=OPS[j];out={}
    for i,c in q.items():
        for m,z in v.items():
            if down and (i&m)==i:add(out,m^i,c*z*sgn(i,m^i))
            if not down and not i&m:add(out,i|m,c*z*sgn(i,m))
    return out
def seed(kind,x):
    if kind=='scalar':return {0:1}
    a,b=x
    if kind=='symmetric':
        d={}
        for j,k in ((a,b),(b,a)):
            u,v=1<<(2*j),1<<(2*k+1)
            add(d,u|v,Q(sgn(u,v),2))
        return d
    u,v=1<<(2*a),1<<(2*b)
    d={u|v:sgn(u,v)}
    if b==a+3:
        for h in range(3):add(d,(1<<(2*h))|(1<<(2*(h+3))),Q(-1,3))
    return d
def word_vectors(initial,words):
    buf={():initial}
    def sub(t):
        if t not in buf:buf[t]=act(t[-1],sub(t[:-1]))
        return buf[t]
    return [sub(tuple(w)) for w in words]
def mod(x,p):
    v=Q(x);return (v.numerator*pow(v.denominator,-1,p))%p
def numeric_basis(seeds,words,H,p):
    mat=np.zeros((len(seeds),4096,len(words)),dtype=np.int64)
    for i,ini in enumerate(seeds):
        for f,d in enumerate(word_vectors(ini,words)):
            for k,v in d.items():mat[i,k,f]=mod(v,p)
    spin=np.array([[mod(x,p) for x in row] for row in H],dtype=np.int64)
    return mat,spin
def low_basis(kind,p):
    db=DB[kind];slots={'scalar':[()],'symmetric':SLOTS,'alternating':PAIRS}[kind]
    seeds=[seed(kind,x) for x in slots]
    return numeric_basis(seeds,db['words'],db['inverse'],p)
IND=np.arange(4096,dtype=np.int64)
BC=np.array([i.bit_count() for i in range(4096)])
PREFIX=np.array([sum(((i>>(j+1)).bit_count()%2)<<j for j in range(12)) for i in range(4096)])
@cache
def pattern(m):
    both=free=drop=0;c=1;t=VAC
    for r in range(11,-1,-1):
        a,b,h=pair(r)
        if not m&a and m&b:continue
        if m&a and not m&b:both|=1<<r;c*=2
        else:free|=1<<r
        if not m&b:t^=b;c*=h*sgn(b,t);drop|=1<<r
        if m&a:c*=sgn(a,t);t|=a
    assert t==m
    L=IND[(IND&~free)==0]|both;R=(free^L)|(both);take=(BC[R]%2)==0;L,R=L[take],R[take]
    # All queried masks have equal numbers of even and odd output flavours.
    assert np.all(BC[L]+BC[R]==12)
    sign=(BC[PREFIX[L]&R]+BC[R&drop]+(BC[R]//2))%2
    return L,R,c*(1-2*sign)
def weight(m):
    return tuple(sum((m>>(4*h+s))&1 for s in range(4))-sum((m>>(4*(h+3)+s))&1 for s in range(4)) for h in range(3))
def masks_for(occ):
    gs=[[sum(1<<(4*h+s) for h in u) for u in combinations(range(6),c)] for s,c in enumerate(occ)]
    return [sum(a) for a in product(*gs)]
def flatten(masks):
    # A terminal zero coefficient per output allows reduceat even for an empty row.
    offsets=[];x=[];y=[];v=[];n=0
    for m in masks:
        a,b,c=pattern(m);offsets.append(n)
        x.append(np.append(a,0));y.append(np.append(b,0));v.append(np.append(c,0));n+=len(a)+1
    return np.concatenate(x),np.concatenate(y),np.concatenate(v),np.array(offsets)
def transfer(B,H,masks,p,pairs=None):
    X,Y,V,offset=flatten(masks);count=len(B)
    if pairs is None:pairs=list(combinations(range(count),2))+[(i,i) for i in range(count)]
    ret=np.zeros((len(pairs),len(masks)),dtype=np.int64);support=[];maps=[];local=[]
    for b in B:
        m=np.flatnonzero(np.any(b,axis=1));a=np.full(4096,len(m),dtype=np.int32);a[m]=np.arange(len(m))
        support.append(m);maps.append(a);local.append(b[m])
    inv64=pow(64,-1,p)
    for r,(i,j) in enumerate(pairs):
        A=local[i];C=local[j]
        tmp=np.zeros((len(A)+1,len(C)+1),dtype=np.int64)
        tmp[:-1,:-1]=((A@H%p)@C.T)%p
        val=tmp[maps[i][X],maps[j][Y]]
        if i!=j:
            val=val+tmp[maps[i][Y],maps[j][X]]
        ret[r]=(np.add.reduceat(V*val,offset)%p)*inv64%p
    return pairs,ret
def rank_rows(M,p):
    piv={};rows=[];cols=[]
    for k,init in enumerate(M):
        v=init.copy()%p
        for i,r in piv.items():
            if v[i]:v=(v-v[i]*r)%p
        nz=np.flatnonzero(v)
        if len(nz):
            i=int(nz[0]);piv[i]=v*pow(int(v[i]),-1,p)%p;rows.append(k);cols.append(i)
    return rows,cols

