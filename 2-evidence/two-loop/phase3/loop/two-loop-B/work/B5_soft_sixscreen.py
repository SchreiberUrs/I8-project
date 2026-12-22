"""Fixed six-plane comparison on maximal first weights. Full six-dimensional spin-frame modules."""
from B5_soft_tate_maps import *
from B5_soft_clifford_modules import eye,extops,O,wedge
from itertools import combinations_with_replacement
T2=(0,3)
size={'zero':0,'small':1,'mid':2,'large':3}
@cache
def six(k,d):
    kk=size[k];j=2*kk-d
    a,delta,wt=extops(j);n=len(wt)
    if d==0:deg=kk;seed=0
    elif d==1:deg=kk-1;seed=1
    elif d==2 and j==4:deg=1;seed=2
    else:deg=0;seed=j
    cols=[]
    if deg>=0:
        for tup in combinations_with_replacement(T2,deg):
            for col in eye(len(extops(seed)[2])):
                t=seed
                for u in tup:col=wedge(O[u],2,col,t);t+=2
                cols.append(col)
    C=np.array(cols,dtype=np.int64).T if cols else np.zeros((n,0),np.int64)
    _,cs,rs=rr(C,P)
    C=C[:,cs]
    class M:pass
    v=M();v.C=C;v.rawD=delta;v.weights=np.array([wt[np.flatnonzero(z)[0]] for z in C.T],int).reshape(-1,3)
    v.back=inv(C[rs]) if cs else np.empty((0,0),np.int64)
    def extract(X):
        Y=v.back@X[rs]%P
        assert not np.any((C@Y-X)%P)
        return Y
    v.extract=extract
    v.A={i:extract(a[i]@C) for i in (1,2,4,5)}
    assert not np.any((C-mod(k,d).C@mod(k,d).extract(C))%P)
    return v
@cache
def sixdiff(k,d):
    m=six(k,d);n=six(k,d+1)
    return np.array([n.extract(z@m.C) for z in m.rawD])
@cache
def ghosts(g,group):
    ops=tuple(range(3)) if group==7 else (1,2)
    mons=list(combinations_with_replacement(range(8),g));ix={t:j for j,t in enumerate(mons)}
    wt=[tuple(W[list(t)].sum(axis=0)) for t in mons];A=np.zeros((6,len(mons),len(mons)),np.int64)
    for i,t in enumerate(mons):
        for h,j in enumerate(t):
            for o in range(6):
                for k in np.flatnonzero(sops[o,:,j]):
                    tt=list(t);tt[h]=k;A[o,ix[tuple(sorted(tt))],i]+=sops[o,k,j]
    highest=[]
    for a in sorted(set(wt)):
        js=[i for i,w0 in enumerate(wt) if w0==a]
        eq=np.vstack([A[o][:,js] for o in ops])
        Y,cs,_=rr(eq,P)
        for free in sorted(set(range(len(js)))-set(cs)):
            v=np.zeros(len(mons),np.int64);v[js[free]]=1;v[np.array(js,int)[cs]]=-Y[:,free]%P
            highest.append((a,v))
    cols=[];labels=[]
    for i,(a,v) in enumerate(highest):
        q=deque([((),v)])
        while q:
            t,y=q.popleft()
            if not np.any(y):continue
            H=np.column_stack(cols+[y])
            if len(rr(H,P)[1])==len(cols):continue
            cols.append(y);labels.append((i,t))
            for o in ops:q.append((t+(o+3,),A[o+3]@y%P))
    assert len(cols)==len(mons)
    c0=np.array([sum(1 for u in product((0,7),repeat=g) if tuple(sorted(u))==t) for t in mons],np.int64)
    co=inv(np.column_stack(cols))@c0%P
    return [(a,[(t,int(x)) for (j,t),x in zip(labels,co) if j==i and x]) for i,(a,v) in enumerate(highest)]
class Fibre:
    def __init__(self,group):
        self.group=group;self.ops=(0,1,2) if group==7 else (1,2)
        self.m=mod if group==7 else six
        self.diff=diff if group==7 else sixdiff
    @cache
    def data(self,d):
        mods=[self.m(k,e) for k,e in zip(K,d)];dims=tuple(len(m.weights) for m in mods)
        w=np.zeros((*dims,3),np.int64)
        for i,m in enumerate(mods):
            s=[1]*4;s[i]=dims[i];w+=m.weights.reshape(*s,3)
        return mods,dims,w.reshape(-1,3)
    @cache
    def ids(self,d,a):return np.flatnonzero(np.all(self.data(d)[2]==a,axis=1))
    def apply(self,d,op,Y,i=None):
        ms,ds,_=self.data(d);x=Y.reshape(*ds,-1)
        def one(i,A):
            sh=np.tensordot(A,x,axes=(1,i));return np.moveaxis(sh,0,i)
        if i is None:r=sum(one(j,m.A[op]) for j,m in enumerate(ms))
        else:
            D=self.diff(K[i],d[i]);r=((-1)**sum(d[:i]))*one(i,D[0]+D[7])
        return r.reshape(-1,Y.shape[1])%P
    @cache
    def hw(self,d,a):
        ids=self.ids(d,a);ms,dims,_=self.data(d);n=int(np.prod(dims));m=len(ids)
        if not m:return np.zeros((n,0),np.int64)
        # Only raise matching weights. Each generator has at most a few images per factor.
        roots0=[self.ids(d,add(a,roots[o])) for o in self.ops]
        out=[]
        ij=np.column_stack(np.unravel_index(ids,dims))
        for o,rs in zip(self.ops,roots0):
            eq=np.zeros((len(rs),m),np.int64);lookup={int(z):i for i,z in enumerate(rs)}
            for h,mo in enumerate(ms):
                A=mo.A[o]
                for r,c in zip(*np.nonzero(A)):
                    js=np.flatnonzero(ij[:,h]==c);to=ij[js].copy();to[:,h]=r
                    dests=np.ravel_multi_index(to.T,dims)
                    eq[[lookup[int(t)] for t in dests],js]+=A[r,c]
            out.append(eq)
        H,cs,_=rr(np.vstack(out),P);fs=sorted(set(range(m))-set(cs))
        z=np.zeros((n,len(fs)),np.int64)
        z[ids[fs]]=eye(len(fs));z[ids[cs]]=-H[:,fs]%P
        return z
    @cache
    def eval(self,d,g):
        out=[]
        for a,terms in ghosts(g,self.group):
            x=self.hw(d,a)
            if not x.shape[1]:continue
            mem={():x}
            def get(t):
                if t not in mem:mem[t]=self.apply(d,t[-1],get(t[:-1]))
                return mem[t]
            out.append(sum(c*get(t) for t,c in terms)%P)
        n=len(self.data(d)[2])
        return np.column_stack(out) if out else np.zeros((n,0),np.int64)
    @cache
    def base(self,g):
        width=0;ss={}
        for d in configs(g):
            x=self.eval(d,g);ss[d]=slice(width,width+x.shape[1]);width+=x.shape[1]
        return width,ss
    def outgoing(self,g):
        width,src=self.base(g);out={}
        for d,s in src.items():
            x=self.eval(d,g)
            if not x.shape[1]:continue
            for i in range(4):
                e=dest(d,i)
                if e not in configs(g+1):continue
                q=self.apply(d,None,x,i)
                if e not in out:out[e]=np.zeros((len(q),width),np.int64)
                out[e][:,s]=q
        return out
def colrank(X):
    if not X.shape[1]:return 0
    # A full tall echelon is unnecessary: retain only independent rows by blocks.
    B=np.empty((0,X.shape[1]),np.int64)
    for i in range(0,len(X),120):
        B=rr(np.vstack((B,X[i:i+120])),P)[0]
        if len(B)==X.shape[1]:break
    return len(B)
def kernel(blocks,n):
    R=np.empty((0,n),np.int64)
    for x in blocks:
        for i in range(0,len(x),120):
            R=rr(np.vstack((R,x[i:i+120])),P)[0]
    R,cols,_=rr(R,P);free=sorted(set(range(n))-set(cols))
    H=np.zeros((n,len(free)),np.int64);H[free]=eye(len(free));H[cols]=-R[:,free]%P
    return H
def prod_apply(ms,dims,x):
    if not x.shape[1]:return np.zeros((int(np.prod([len(m) for m in ms])),0),np.int64)
    y=x.reshape(*dims,-1)
    for i,C in enumerate(ms):y=np.moveaxis(np.tensordot(C,y,axes=(1,i)),0,i)%P
    return y.reshape(-1,x.shape[1])
def run():
    A=Fibre(7);F=Fibre(5)
    n,idx=A.base(2);m,idf=F.base(2)
    print('dimensions at c0',K,n,m,flush=True)
    da=A.outgoing(2);df=F.outgoing(2)
    za=kernel(da.values(),n);zf=kernel(df.values(),m)
    print('kernels',za.shape,zf.shape,flush=True)
    bd=A.outgoing(1);b=A.base(1)[0]
    # Invariant compact scalar pairing at the common real unit-spinor orbit.
    orth=np.zeros((b,za.shape[1]),np.int64)
    cross=np.zeros((zf.shape[1],za.shape[1]),np.int64)
    for d,s in idx.items():
        ms,ds,_=A.data(d);fs,dfs,_=F.data(d)
        y=A.eval(d,2)@za[s]%P
        if not np.any(y):continue
        gram=prod_apply([v.C.T@v.C for v in ms],ds,y)
        if d in bd:orth+=bd[d].T@gram%P
        z=F.eval(d,2)@zf[idf[d]]%P
        if z.shape[1]:
            ov=prod_apply([v.C.T@u.C for v,u in zip(fs,ms)],ds,y)
            cross+=z.T@ov%P
    harm=kernel([orth%P],za.shape[1])
    rel=cross@harm%P
    print('original harmonic',harm.shape[1],'seen on sixplane',colrank(rel),'cross shape',rel.shape,flush=True)
    return za,zf,harm,rel
if __name__=='__main__':run()
