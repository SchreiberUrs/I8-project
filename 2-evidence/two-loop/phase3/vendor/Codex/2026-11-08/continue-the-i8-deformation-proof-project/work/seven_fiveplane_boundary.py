"""Detect all low-weight five-plane Bose contacts on the four-plane momentum sublocus."""
from itertools import combinations,combinations_with_replacement,permutations,product
from math import prod
from pathlib import Path
import json,sys
import numpy as np
import geometric_trace_map as M
import five_angular_frames as K
import seven_fiveplane_flags as B
import five_chain_basis as C
p=1009;root=B.root;n=7;es=list(combinations(range(n),2));ts=list(combinations(range(n),3))
group=list(permutations(range(n)))
def images(sets):
    return np.array([[sets.index(tuple(sorted(w[i] for i in s))) for s in sets] for w in group],dtype=np.int64)
emap,tmap=images(es),images(ts)
def ker(A):
    r,cols,_=M.rr(A,p);free=sorted(set(range(A.shape[1]))-set(cols))
    out=np.zeros((len(free),A.shape[1]),dtype=np.int64);out[:,free]=np.eye(len(free),dtype=int);out[:,cols]=-r[:,free].T%p
    return out
def det(X):
    r,cs,_=M.rr(X,p)
    return M.det(X,p) if len(cs)==len(X) else 0
def data(seed):
    rng=np.random.default_rng(seed);la=rng.integers(0,p,(2,n));ti=rng.integers(0,p,(2,n-2))@ker(la)%p
    L=np.zeros((4,2*n),dtype=np.int64);L[:2,::2]=la;L[2:,1::2]=ti
    J=np.kron(np.eye(n,dtype=int),K.J2)
    u=rng.integers(0,p,2*n-4)@ker(L@J)%p
    v=rng.integers(0,p,2*n-5)@ker(np.vstack((L,u))@J)%p
    Z=np.vstack((L,u,v));assert not np.any(Z@J@Z.T%p)
    leg=lambda f:[2*i+j for i in f for j in (0,1)]
    ss=np.array([det(L[:,leg(s)]) for s in es]);tt=np.array([det(Z[:,leg(s)]) for s in ts])
    x,y=Z[:,::2].T,Z[:,1::2].T
    bs=(x[:,:,None]*y[:,None,:]-y[:,:,None]*x[:,None,:])%p
    w=bs[:,C.u6[0],C.u6[1]];hh=(w@C.hp.reshape(15,-1)%p).reshape(7,15,15);vh=w@hh%p
    form=np.zeros((6,6),dtype=int);form[:4,:4]=K.J4
    vb=bs[:,None]@form@bs[None,:]%p;u2=((vb+vb.swapaxes(0,1))[:,:,C.u6[0],C.u6[1]]%p).reshape(49,15)
    v3=vb[:,:,None]@form@bs[None,None,:]%p
    u3=((v3+v3.transpose(2,1,0,3,4))[:,:,:,C.u6[0],C.u6[1]]%p).reshape(343,15)
    return ss,tt,{k:v.reshape(-1)%p for k,v in zip('TCDE',(vh@w.T,vh@u2.T,vh@u3.T,(u2@hh%p)@u2.T))}
def run():
    d=[data(s) for s in range(731,747)];ss,tt=np.array([s for s,t,v in d]),np.array([t for s,t,v in d]);recs=[]
    for i,need in enumerate((2,1,2,1)):
        seen=set();v0=[];tabs=[]
        for b,a in product(combinations_with_replacement(range(len(es)),3-i),combinations_with_replacement(range(len(ts)),i)):
            if (b,a) in seen:continue
            e=np.sort(emap[:,b],axis=1);t=np.sort(tmap[:,a],axis=1)
            seen.update((tuple(ee),tuple(hh)) for ee,hh in zip(e,t))
            z=np.ones((len(d),len(group)),dtype=np.int64)
            for j in range(3-i):z=z*ss[:,e[:,j]]%p
            for j in range(i):z=z*tt[:,t[:,j]]%p
            col=z.sum(axis=1)%p
            _,cols,rows=M.rr(np.array(v0+[col]).T,p)
            if len(cols)>len(v0):
                v0.append(col);tabs.append((b,a))
                if len(v0)==need:break
        if i==2 and len(v0)<need:
            tables={k:np.stack([v[k] for s,t,v in d]) for k in 'TCDE'};ng=np.array(group)
            rng=np.random.default_rng(7135)
            for trial in range(700):
                kinds=('CC','TD','TE')[trial%3];tab=[];z=1
                for k in kinds:
                    ids=tuple(map(int,rng.choice(7,dict(T=3,C=4,D=5,E=5)[k],replace=False)))
                    v=np.zeros(len(ng),dtype=int)
                    for j in ids:v=7*v+ng[:,j]
                    z=z*tables[k][:,v]%p;tab.append((k,ids))
                col=z.sum(axis=1)%p
                _,cols,rows=M.rr(np.array(v0+[col]).T,p)
                if len(cols)>len(v0):v0.append(col);tabs.append(tab)
                if len(v0)==need:break
        mat=np.array(v0).T;_,_,rows=M.rr(mat,p) if len(v0) else ([],[],[])
        print('highest trace grade',i,'four-plane pencil rank',len(v0),'of',need,flush=True)
        recs.append(dict(i=i,upper=need,rank=len(v0),tableaux=tabs,rows=rows,minor=M.det(mat[rows],p) if v0 else 0))
    (root/'seven-fiveplane-boundary-14.json').write_text(json.dumps(dict(prime=p,seeds=list(range(731,747)),sectors=recs)))
if __name__=='__main__':run()
