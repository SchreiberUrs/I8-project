"""Invariant coefficient tensors for two hardened G's and one six-charge relation."""
from B5_soft_sixscreen import *
from B5_soft_four_grav import nspace
from B5_soft_clifford_modules import vops,Vwt,G,masks,sg
from itertools import combinations,permutations
from math import prod
class Mod:
    def __init__(self,A,weights):self.A=A;self.weights=weights
@cache
def vec(b):
    ts=list(combinations_with_replacement(range(7),b));ids={t:i for i,t in enumerate(ts)}
    A=np.zeros((6,len(ts),len(ts)),np.int64)
    for j,t in enumerate(ts):
        for s,k in enumerate(t):
            for o in range(6):
                for y in np.flatnonzero(vops[o,:,k]):
                    z=list(t);z[s]=y;A[o,ids[tuple(sorted(z))],j]+=vops[o,y,k]
    wt=np.array([sum((Vwt[k] for k in t),np.zeros(3,int)) for t in ts])
    m=Mod(A,wt);m.ts=ts
    return m
@cache
def ext(p):
    a,_,w=extops(p);return Mod(a,w)
class Product:
    def __init__(self,b,p,t,q):
        self.keys=(b,p,t,q);self.mods=(vec(b),ext(p),vec(t),ext(q))
        self.dims=tuple(len(v.weights) for v in self.mods)
        w=np.zeros((*self.dims,3),np.int64)
        for i,m in enumerate(self.mods):
            shp=[1]*4;shp[i]=self.dims[i];w+=m.weights.reshape(*shp,3)
        self.ws=w.reshape(-1,3);self.char=dict(zip(*self.counts()))
    def counts(self):
        w,c=np.unique(self.ws,axis=0,return_counts=True);return map(tuple,w),c
    @cache
    def ids(self,a):
        fl=np.flatnonzero(np.all(self.ws==a,axis=1));return fl,np.column_stack(np.unravel_index(fl,self.dims))
    @cache
    def links(self,a,o):
        f,i=self.ids(a);r,_=self.ids(add(a,roots[o]));idx={z:j for j,z in enumerate(r)}
        rs=[];cs=[];vs=[]
        for h,m in enumerate(self.mods):
            A=m.A[o]
            for y,x in zip(*np.nonzero(A)):
                jj=np.flatnonzero(i[:,h]==x);u=i[jj].copy();u[:,h]=y
                js=np.ravel_multi_index(u.T,self.dims);rs.extend(idx[z] for z in js);cs.extend(jj);vs.extend([int(A[y,x])]*len(jj))
        return len(r),tuple(np.asarray(v,np.int32) for v in (rs,cs,vs))
    def rank_hw(self,a):
        rho=(5,3,1);ans=0
        for p in permutations(range(3)):
            s=(-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:])
            for sig in product((1,-1),repeat=3):
                w=tuple(u+v-b*rho[n] for u,v,b,n in zip(a,rho,sig,p))
                ans+=s*prod(sig)*self.char.get(w,0)
        return int(ans)
    def highest(self,a):
        m=len(self.ids(a)[0]);n=self.rank_hw(a)
        if not n:return np.zeros((m,0),np.int64)
        rows=[]
        for o in range(3):
            l,(r,c,v)=self.links(a,o);z=[{} for _ in range(l)]
            for i,j,u in zip(r.tolist(),c.tolist(),v.tolist()):z[i][j]=u%P
            rows+=z
        piv={};rows.sort(key=len)
        for z in rows:
            while z:
                j=min(z);u=z[j]
                if j not in piv:
                    coef=pow(u,-1,P);piv[j]={k:b*coef%P for k,b in z.items()};break
                for k,b in piv[j].items():
                    v=(z.get(k,0)-u*b)%P
                    if v:z[k]=v
                    else:z.pop(k,None)
        free=sorted(set(range(m))-set(piv));assert len(free)==n,(self.keys,n,len(free))
        H=np.zeros((m,n),np.int64);H[free]=eye(n)
        for j,z in sorted(piv.items(),reverse=True):H[j]=-np.array(list(z.values()),np.int64)@H[list(z)]%P
        return H
    def apply(self,a,o,H):
        l,(r,c,v)=self.links(a,o);out=np.zeros((l,H.shape[1]),np.int64)
        np.add.at(out,r,v[:,None]*H[c]);return out%P
@cache
def rel():
    m=mod('large',0);C=nspace(m.C.T)
    # Compact orthogonal complement is the unique irreducible 21 in exterior six.
    _,_,rs=rr(C,P);back=inv(C[rs])
    A=np.array([back@(x@C)[rs]%P for x in extops(6)[0]])
    assert all(not np.any((C@a-x@C)%P) for a,x in zip(A,extops(6)[0]))
    A=-A.transpose(0,2,1)%P
    w=-np.array([extops(6)[2][np.flatnonzero(c)[0]] for c in C.T]);wt=(2,2,0)
    js=np.flatnonzero(np.all(w==wt,axis=1));assert len(js)==1
    v=eye(21)[js[0]];X=[];words=[];weights=[]
    todo=deque([((),wt,v)])
    while todo:
        t,a,y=todo.popleft()
        if not np.any(y) or len(rr(np.column_stack(X+[y]),P)[1])==len(X):continue
        words.append(t);weights.append(a);X.append(y)
        for o in (3,4,5):todo.append((t+(o,),add(a,roots[o]),A[o]@y%P))
    assert len(X)==21
    return words,weights,inv(np.column_stack(X))@C.T%P
def families():
    for s in (0,1,2):
        for b in range(s+1):
            for t in range(3-s):yield b,4+s-2*b,t,6-s-2*t
class Tensors:
    def __init__(self,key):
        self.obj=Product(*key);a=(2,2,0);H=self.obj.highest(a);self.n=H.shape[1]
        self.data=[];memo={(): (a,H)}
        if not self.n:return
        def get(t):
            if t not in memo:
                b,y=get(t[:-1]);memo[t]=(add(b,roots[t[-1]]),self.obj.apply(b,t[-1],y))
            return memo[t]
        words,weights,co=rel()
        for j in range(28):
            js=np.flatnonzero(co[:,j])
            if not len(js):self.data.append(None);continue
            a=weights[js[0]];y=sum(co[h,j]*get(words[h])[1] for h in js)%P
            self.data.append((self.obj.ids(a)[1],y))
    def evaluated(self,z1,z2):
        b,p,t,q=self.obj.keys;ds=self.obj.dims
        f=np.array([prod(int(z1[i]) for i in u)%P for u in vec(b).ts],np.int64)
        g=np.array([prod(int(z2[i]) for i in u)%P for u in vec(t).ts],np.int64)
        for el in self.data:
            y=np.zeros((ds[1],ds[3],self.n),np.int64)
            if el is not None:
                ids,x=el;i,j,k,l=ids.T;np.add.at(y,(j,l),(f[i]*g[k]%P)[:,None]*x)
            yield y%P
if __name__=='__main__':
    for k in families():
        s=Tensors(k);print(k,s.n,flush=True)
