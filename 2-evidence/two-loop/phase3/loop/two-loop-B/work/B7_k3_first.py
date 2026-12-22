"""First-velocity k3 screen and physical/finite joint models for all placements."""
import os,sys
os.environ.setdefault('I8_TATE_PRIME','1000003')
from functools import cache
from itertools import combinations_with_replacement
from collections import Counter
import B7_k4_module as B
from B7_intrinsic_char import physical,padded
from B5_soft_mixed_exact import Exact
import B5_soft_mixed_shift as Mix
from B5_soft_mixed_character import tens,inv
from B5_soft_clifford_modules import mod,diff
from B5_soft_top_pair_basis import Product
from types import SimpleNamespace
from math import prod
import numpy as np,json
from hashlib import sha256
from pathlib import Path
W=B.R
@cache
def raw(d):return B.raw(d+2)
@cache
def basis(d):
    A,D,wt=raw(d);C=[]
    if d in (0,1):
        for seq in combinations_with_replacement(range(7),3-d):
            for j in range(len(B.masks(8,d))):
                z=np.zeros((7,len(B.masks(8,4-d))),np.int64)
                for i,c in Counter(seq).items():
                    s=list(seq);s.remove(i);z[i]=c*B.omprod(tuple(s),j,d)
                C.append(np.r_[z.ravel(),B.omprod(seq,j,d)])
        C=B.select(np.array(C).T,wt)
    elif d==2:
        C=np.vstack((np.zeros((7*28,28),np.int64),mod('mid',0).C))
        C=B.select(np.column_stack([*(f@basis(1) for f in raw(1)[1]),C]),wt)
    else:C=B.eye(len(wt))
    assert C.shape==(padded(3,1,d),padded(3,1,d)-physical(3,1,d)),(d,C.shape)
    return C
@cache
def frame(d,dualQ):
    # In physical top coordinates f the same raw dual word sits at deficit f-4.
    A,D,wt=raw(d);n=len(wt);C=basis(d) if d>=0 else np.zeros((n,0),np.int64)
    cols=[];left=[];ws=[]
    for w in sorted(set(map(tuple,wt))):
        rs=np.flatnonzero(np.all(wt==w,axis=1));js=np.flatnonzero(np.any(C[rs],axis=0));r=len(js);m=r if dualQ else len(rs)-r
        if not m:continue
        if r and r<len(rs):
            E,U=B.fmpz_mat(C[np.ix_(rs,js)].tolist()).hnf(transform=True)
            assert all(not E[i,j] for i in range(r,E.nrows()) for j in range(r))
            V=np.array(U.inv().tolist(),np.int64);U=np.array(U.tolist(),np.int64)
        else:U=V=B.eye(len(rs))
        H=np.zeros((n,m),np.int64);L=np.zeros((m,n),np.int64)
        H[rs]=V[:,:r] if dualQ else U[r:].T;L[:,rs]=U[:r] if dualQ else V[:,r:].T
        cols.append(H);left.append(L);ws.extend([w if dualQ else tuple(-x for x in w)]*m)
    H=np.column_stack(cols);L=np.vstack(left);assert np.array_equal(L@H,B.eye(len(L)))
    if dualQ:assert np.array_equal(H@L@C,C)
    else:assert not np.any(C.T@H)
    gen=A if dualQ else -A.transpose(0,2,1)
    X=np.array([L@a@H for a in gen]);assert all(np.array_equal(H@x,a@H) for x,a in zip(X,gen))
    return SimpleNamespace(C=H,left=L,A=X%B.P,weights=np.array(ws))
@cache
def charge(d,q):
    a=frame(d,q);e=d+1 if q else d-1;b=frame(e,q)
    D=raw(d)[1] if q else raw(e)[1].transpose(0,2,1)
    X=np.array([b.left@x@a.C for x in D])
    assert all(np.array_equal(b.C@y,x@a.C) for x,y in zip(D,X))
    return X%B.P
class Model(Exact):
    def __init__(self,ks,dual):
        self.ks=ks;self.dual=dual;self.g=7;self.roots=(0,1,2)
        size=Mix.size
        top=[8 if k=='raised' else 10-2*size[k] for k in ks[:3]]+[2]
        if ks[3]=='raised':top[3]=4
        K=sum(3 if k=='raised' else size[k] for k in ks)
        self.cap=tuple([v-2 for v in top[:3]]+[6 if ks[3]=='raised' else 2*size[ks[3]]])
        self.degree=sum(top)-(22-2*K//3)
    def module(self,d,i):
        if self.ks[i]!='raised':return Mix.slot(self.ks[i],d[i],i==3,7)
        if i<3:return frame(d[i]-4,False)
        Q=frame(d[i],True)
        return SimpleNamespace(weights=-Q.weights,A=-Q.A.transpose(0,2,1)%B.P)
    @cache
    def H(self,d):
        def links(a,o):
            bs=[self.link(d,a,o,i) for i in range(4)]
            return bs[0][1],tuple(np.concatenate([b[2][j] for b in bs]) for j in range(3))
        ch=tens([Counter(map(tuple,self.module(d,i).weights)) for i in range(4)])
        obj=SimpleNamespace(keys=d,ids=lambda a:self.indices(d,a),rank_hw=lambda a:inv(ch),links=links)
        return Product.highest(obj,(0,0,0))
oldmap=Mix.mapslot
def maps(k,d,q,g):
    if k!='raised':return oldmap(k,d,q,g)
    return charge(d-1,True).transpose(0,2,1) if q else charge(d-4,False)
Mix.mapslot=maps
def run(key):
    names={'0':'zero','1':'small','2':'mid','3':'large','R':'raised'};ks=tuple(names[c] for c in key);r=[]
    for du,o in ((False,[7]),(True,range(8))):
        m=Model(ks,du);n,G=m.measure(o);r.append(G.rank());print(key,du,n,r[-1],flush=True)
    h=n-sum(r);assert h>=0
    p=W/f'B7-k3-{key}.json';p.write_text(json.dumps(dict(legs=key,degree=m.degree,n=n,ranks=r,H=h,
        inputs={x.name:sha256(x.read_bytes()).hexdigest() for x in (Path(__file__),W/'B7_k4_module.py',W/'B7_intrinsic_char.py',W/'B5_soft_mixed_exact.py')}),indent=1)+'\n')
    print('raised high',key,h,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='basis':print([basis(d).shape for d in range(7)])
    else:run(sys.argv[1])
