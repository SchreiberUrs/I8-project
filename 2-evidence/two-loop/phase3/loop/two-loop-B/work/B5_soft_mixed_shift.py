"""One dimension shift for the other minimal four-soft gradings with sum k=9."""
from B5_soft_sixscreen import *
from B5_soft_clifford_modules import masks,sg
from B5_soft_four_grav import nspace
class Slot:
    def __init__(self,k,d,qslot,group=7):
        self.k=k;self.d=d;self.qslot=qslot
        Q=mod if group==7 else six
        if qslot:
            m=Q(k,d);self.weights=-m.weights;self.A={o:-m.A[o].T%P for o in (0,1,2,3,4,5) if group==7 or o in (1,2,4,5)}
            self.D=(diff if group==7 else sixdiff)(k,d-1).transpose(0,2,1) if d else None
        else:
            t=10-2*size[k]-d
            a,self.raw,ws=extops(d);n=len(ws)
            if t>2:C=eye(n)
            else:
                miss=Q(k,2-t).C
                ids={m:i for i,m in enumerate(masks(8,8-d))}
                eq=np.array([sg(j,255^j)*miss[ids[255^j]] for j in masks(8,d)],np.int64).T
                C=nspace(eq)
            _,cs,rs=rr(C,P);self.C=C
            self.back=inv(C[rs]);self.rs=rs
            self.weights=np.array([ws[np.flatnonzero(y)[0]] for y in C.T],int).reshape(-1,3)
            self.A={o:self.extract(a[o]@C) for o in range(6) if group==7 or o in (1,2,4,5)}
    def extract(self,x):
        y=self.back@x[self.rs]%P
        assert not np.any((self.C@y-x)%P)
        return y
@cache
def slot(k,d,q,g):return Slot(k,d,q,g)
@cache
def mapslot(k,d,q,g):
    m=slot(k,d,q,g)
    if q:return m.D
    n=slot(k,d-1,q,g)
    return np.array([n.extract(z@m.C) for z in m.raw])
def chrank(A):return len(rr(A,P)[1])
class Mixed:
    def __init__(self,ks,group,dual=False):
        self.ks=ks;self.g=group;self.dual=dual
        self.cap=tuple((2*size[k] if i==3 else 10-2*size[k]-(2 if group==7 else 0)) for i,k in enumerate(ks))
        self.top=sum(2 if i==3 else 10-2*size[k] for i,k in enumerate(ks))
        self.degree=self.top-14
        self.roots=(0,1,2) if group==7 else (1,2)
    def ds(self,n):return [d for d in product(*(range(min(n,c)+1) for c in self.cap)) if sum(d)==n]
    def module(self,d,i):return slot(self.ks[i],d[i],i==3,self.g)
    @cache
    def indices(self,d,a):
        mm=[self.module(d,i).weights for i in range(4)]
        if self.dual:mm=[-w for w in mm]
        gs=[{w:np.flatnonzero(np.all(v==w,axis=1)) for w in set(map(tuple,v))} for v in mm];ids=[]
        # Pair sums avoid cubic repeated lookups for large bottom tensors.
        right={}
        for u,v in product(gs[2],gs[3]):right.setdefault(add(u,v),[]).append((u,v))
        for u,v in product(gs[0],gs[1]):
            need=tuple(k-r-s for k,r,s in zip(a,u,v))
            for x,y in right.get(need,()):ids.extend(product(gs[0][u],gs[1][v],gs[2][x],gs[3][y]))
        ar=np.array(ids,dtype=np.int32).reshape(-1,4)
        return ar,{tuple(v):j for j,v in enumerate(ar)}
    def link(self,d,a,o,i,c=False):
        if c:
            e=list(d);e[i]+=1 if self.dual else -1;e=tuple(e)
            if e[i]<0 or e[i]>self.cap[i]:return None
            delta=tuple(W[o]);M=mapslot(self.ks[i],e[i] if self.dual else d[i],i==3,self.g)[o]
            if self.dual:M=M.T
            M=M*((-1)**sum(d[:i]))
        else:
            e=d;delta=roots[o];M=self.module(d,i).A[o]
            if self.dual:M=-M.T
        ar,_=self.indices(d,a);to,ids=self.indices(e,add(a,delta));rs=[];cs=[];vs=[]
        for y,x in zip(*np.nonzero(M)):
            js=np.flatnonzero(ar[:,i]==x);end=ar[js].copy();end[:,i]=y
            rs.extend(ids[tuple(v)] for v in end);cs.extend(js);vs.extend([int(M[y,x])]*len(js))
        return e,len(to),tuple(np.asarray(v,np.int32) for v in (rs,cs,vs))
    @cache
    def H(self,d):
        a=(0,0,0);n=len(self.indices(d,a)[0])
        if not n:return np.zeros((0,0),np.int64)
        mats=[]
        for o in self.roots:
            M=np.zeros((len(self.indices(d,roots[o])[0]),n),np.int64)
            for i in range(4):
                _,_,(r,c,v)=self.link(d,a,o,i);np.add.at(M,(r,c),v)
            mats.append(M%P)
        return nspace(np.vstack(mats))
    def cheb(self,a,states,o):
        out={}
        for d,x in states.items():
            if not x.shape[1] or not np.any(x):continue
            for i in range(4):
                z=self.link(d,a,o,i,True)
                if z is None:continue
                e,n,(r,c,v)=z
                if not len(r):continue
                if e not in out:out[e]=np.zeros((n,x.shape[1]),np.int64)
                np.add.at(out[e],r,v[:,None]*x[c])
        return {d:y%P for d,y in out.items()}
    def rank(self,sequence):
        n=0;ss={}
        for d in self.ds(self.degree):
            h=self.H(d);ss[d]=slice(n,n+h.shape[1]);n+=h.shape[1]
        X={}
        for d,s in ss.items():
            if s.start!=s.stop:
                h=self.H(d);x=np.zeros((len(h),n),np.int64);x[:,s]=h;X[d]=x
        a=(0,0,0)
        for o in sequence:
            X=self.cheb(a,X,o);a=add(a,W[o])
        return n,n-kernel(X.values(),n).shape[1]
def run(ks,g=7):
    m=Mixed(ks,g);n,r=m.rank([7] if g==7 else [7,])
    if g==5:
        # A row from each irreducible Spin5 spinor is required.
        data={};n0=0
        for d in m.ds(m.degree):
            h=m.H(d);data[d]=slice(n0,n0+h.shape[1]);n0+=h.shape[1]
        xs={}
        for d,s in data.items():
            h=m.H(d)
            if h.shape[1]:x=np.zeros((len(h),n0),np.int64);x[:,s]=h;xs[d]=x
        r=n0-kernel([y for o in (6,7) for y in m.cheb((0,0,0),xs,o).values()],n0).shape[1]
    t=Mixed(ks,g,True);nn,im=t.rank(range(8));assert n==nn
    print('k',ks,'group',g,'joint scalar cochains',n,'out/top lower ranks',r,im,'H bound',n-r-im,flush=True)
if __name__=='__main__':
    for ks in [('large','large','mid','small'),('large','mid','mid','mid')]:run(ks)
