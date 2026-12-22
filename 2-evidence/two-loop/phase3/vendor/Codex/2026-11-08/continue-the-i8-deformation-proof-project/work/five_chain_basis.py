"""Explicit little-invariant Lorentz-chain contacts and exact dimension saturation."""
from itertools import combinations,permutations,product
from functools import cache
from math import prod
import json,sys,numpy as np
import five_angular_frames as K
import five_angular_fibre as E
import five_odd_contact as O
import five_pure_angular as A
import geometric_trace_map as M
from three_dimensional_trace import tri,edges,parity
root=A.root
pairs6=list(combinations(range(6),2));u6=np.array(pairs6).T
hp=np.zeros((15,15,15),dtype=np.int64)
for i,e in enumerate(pairs6):
    for j,f in enumerate(pairs6):
        for h,g in enumerate(pairs6):
            if len(set(e+f+g))==6:hp[i,j,h]=parity(e+f+g)
ext=np.zeros((6,4,4),dtype=np.int64)
for h,(a,b) in enumerate(E.pairs):ext[h,a,b]=1;ext[h,b,a]=-1
def det5(X,p):
    r=1
    for i in range(5):
        j=np.flatnonzero(X[i:,i]%p)
        if not len(j):return 0
        j=i+int(j[0])
        if j!=i:X[[j,i]]=X[[i,j]];r=-r
        z=int(X[i,i])%p;r=r*z%p;X[i]=X[i]*pow(z,-1,p)%p
        for j in range(i+1,5):X[j]=(X[j]-X[j,i]*X[i])%p
    return r
def chains(L,R,chi,p,need=('T','C','D','E')):
    # chi is a decomposable two-form except when basis polarizations are assembled linearly.
    a,b=next((a,b) for (a,b),v in zip(E.pairs,chi) if v%p)
    X=np.einsum('i,ijk->jk',chi,ext)%p
    rows=np.stack((X[a],X[b]*pow(int(X[a,b]),-1,p)%p))
    assert np.array_equal(E.pl(rows)%p,chi%p)
    Z=np.vstack((L,rows@R%p))
    B=K.blocks(Z,p);J=np.zeros((6,6),dtype=np.int64);J[:4,:4]=K.J4
    v=B[:,u6[0],u6[1]]
    H=(v@hp.reshape(15,-1)%p).reshape(6,15,15)
    vh=(v@H%p).transpose(0,1,2)
    out={'T':(vh@v.T%p).reshape(-1)}
    if any(k in need for k in ('C','D','E')):
        Z2=B[:,None]@J@B[None,:]%p;Z2a=(Z2+Z2.swapaxes(0,1))%p
        v2=Z2a[:,:,u6[0],u6[1]].reshape(36,15)
        out['C']=(vh@v2.T%p).reshape(-1)
        if 'E' in need:out['E']=(v2@H%p@v2.T%p).reshape(-1)
        if 'D' in need:
            Z3=(Z2[:,:,None]@J@B[None,None,:])%p
            Z3=(Z3+Z3.transpose(2,1,0,3,4))%p;v3=Z3[:,:,:,u6[0],u6[1]].reshape(216,15)
            out['D']=(vh@v3.T%p).reshape(-1)
    return out
def skew_chis(x,p):
    V=ext[:,None]@K.JR@ext[None,:];V=V-V.transpose(1,0,2,3)
    W=np.einsum('a,ijab,b->ij',x,V,x)%p
    a,b=next((a,b) for a,b in combinations(range(6),2) if W[a,b])
    u=W[a];v=W[b]*pow(int(W[a,b]),-1,p)%p
    assert np.array_equal((u[:,None]*v[None,:]-v[:,None]*u[None,:])%p,W)
    return u,v
def pre(reptype,p,n=40):
    ar=[];seeds=[]
    for seed in range(210,510):
        try:
            u=K.init(seed,p);L,R=K.at(u,1,p);rng=np.random.default_rng(412+seed)
            if reptype=='vector':
                chi=E.pl(K.isotropic(5881+seed,p))%p;ch=[chains(L,R,chi,p)]
            else:
                x=rng.integers(-9,10,4);cs=skew_chis(x,p);ch=[chains(L,R,c,p) for c in cs]
        except (AssertionError,StopIteration,ValueError):continue
        B=K.blocks(L,p);v=B[:,None]+B[None,:]
        s=(v[:,:,0,1]*v[:,:,2,3]-v[:,:,0,2]*v[:,:,1,3]+v[:,:,0,3]*v[:,:,1,2])%p
        vol=det5(B[:5,[0,0,0,1,1],[1,2,3,2,3]].copy(),p)
        if not vol:continue
        arr={k:np.stack([h[k] for h in ch],axis=1) for k in ch[0]}
        arr['s']=s.reshape(-1,1);arr['V']=np.array([[vol]])
        ar.append(arr);seeds.append(seed)
        if len(ar)==n:break
    return {k:np.stack([a[k] for a in ar],axis=1) for k in ar[0]},seeds
@cache
def pm(t):
    v=np.zeros(720,dtype=np.int64)
    for i in t:v=6*v+O.P[:,i]
    return v
def canon(t):return [(k,tuple(s)) for k,s in t]
def value(z,tab,sp,p):
    scal=np.ones((720,1),dtype=np.int64);vs=[]
    for k,t in canon(tab):
        if k=='V':scal=scal*z[k][0,:,0]*O.sg[:,None]%p
        else:
            v=z[k][pm(t)]
            if k=='s' or not sp:scal=scal*v[:,:,0]%p
            else:vs.append(v)
    if sp:
        assert len(vs)==4
        for a,b in ((vs[0],vs[1]),(vs[2],vs[3])):scal=scal*((a[:,:,0]*b[:,:,1]-a[:,:,1]*b[:,:,0])%p)%p
    return scal.sum(axis=0)%p
cost={'T':2,'C':3,'D':4,'E':4}
def scheme(i):
    out=[]
    for w in product(cost,repeat=i if i>=0 else 4):
        if i>=0 and tuple(sorted(w))!=w:continue
        rest=12-sum(cost[t] for t in w)
        if rest>=0 and not rest%2:out.append(w+('s',)*(rest//2))
        if rest>=5 and (rest-5)%2==0:out.append(w+('V',)+('s',)*((rest-5)//2))
    return out
def term(k,rng):
    rand=lambda n:rng.choice(6,n,replace=False).tolist()
    if k=='V':return k,[]
    if k=='s':return k,rand(2)
    if k=='T':return k,rand(3)
    if k=='C':return k,rand(4)
    if k=='D':
        a,b,c,e=rand(4);d=int(rng.choice([u for u in range(6) if u not in (c,e)]));return k,[a,b,c,d,e]
    a,b,c=rand(3);d,e=rng.choice([u for u in range(6) if u!=a],2,replace=False).tolist();return k,[a,b,c,d,e]
def generate(i,maxit,p=1009):
    data,seeds=pre('spin' if i<0 else 'vector',p);old=json.loads((root/'five-pure-bose.json').read_text())
    tabs=[];pivs={};tgt={-1:19,0:13,1:7,2:28,3:8,4:19}[i];sp=i<0
    def keep(tab):
        v=value(data,tab,sp,p)
        for j,w in pivs.items():v=(v-v[j]*w)%p
        nz=np.flatnonzero(v)
        if len(nz):
            j=int(nz[0]);pivs[j]=v*pow(int(v[j]),-1,p)%p;tabs.append(tab)
    for s,t in next(r['tabs'] for r in old if r['i']==i):keep([('s',x) for x in s]+[('T',x) for x in t])
    rng=np.random.default_rng(i+494);modes=scheme(i);print('initial index',i,'rank',len(pivs),'target',tgt,flush=True)
    for it in range(maxit):
        if len(pivs)>=tgt:break
        mode=modes[int(rng.integers(len(modes)))];tab=[term(k,rng) for k in mode];keep(tab)
        if (it+1)%2000==0:print('index',i,'trials',it+1,'rank',len(pivs),flush=True)
    print('index',i,'final rank',len(pivs),'target',tgt,flush=True)
    (root/f'five-chain-basis-{i}.json').write_text(json.dumps(dict(i=i,target=tgt,seeds=seeds,tableaux=tabs,rank=len(pivs)),separators=(',',':')))
if __name__=='__main__':generate(*map(int,sys.argv[1:3]))
