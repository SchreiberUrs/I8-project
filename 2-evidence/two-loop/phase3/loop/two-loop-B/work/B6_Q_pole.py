"""Physical rational inner exchange on a 3321 distinguished cut over Q."""
from B6_Q_order import ring,quotient
from B6_exact_pull import J,X,probe,wordminors,cut,FLAGS,XI,np,fmpq,W,af
from A0010_volumes import exterior_tab
from B6_gx_fast import tables
from B6_gx_pole import AB
from itertools import combinations
from functools import cache
from math import prod
import json,sys
def smul(x,y):
    x,y=X.balance(x,y);sx=np.any(x!=0,axis=tuple(range(1,x.ndim)));sy=np.any(y!=0,axis=tuple(range(1,y.ndim)))
    z=np.zeros((J.N,*np.broadcast_shapes(x.shape[1:],y.shape[1:])),dtype=object)
    for k,ii in enumerate(J.dots):
        for a,b in ii:
            if sx[a] and sy[b]:z[k]+=x[a]*y[b]
    return z
def exterior(v):
    a=v[:,:,0];n=v.shape[-1]
    for t in range(2,v.shape[-2]+1):
        a=sum(s*smul(a[:,:,prev],v[:,:,t-1,ix]) for prev,ix,s in exterior_tab(n,t))
    return a
def triplets(L,R):
    l,dl=X.pack(L);r,dr=X.pack(R)
    x=exterior(l[:,None])[:,0];y=exterior(r[:,np.array(AB),:])
    v=sum(s*smul(x[:,i,None],y[:,:,j].transpose(0,2,1)) for i,j,s in tables())
    return v,dl**4*dr**2
def star(v):
    out=np.zeros_like(v)
    for k,ab in enumerate(AB):
        e=15;sg=1
        for i in ab:
            j=(i+2)%4;sg*=(-1)**((e%(1<<j)).bit_count())*(1 if i<2 else -1);e^=1<<j
        n=AB.index(tuple(i for i in range(4) if e>>i&1));out[:,n]=sg*v[:,k]
    return out
def current(Z,pp,C,v):
    y=smul(Z,v[:,None,:]).sum(axis=2)
    if not np.any(y):return J.unit*0
    bs=[]
    for i,j in pp:bs.append(smul(y[:,i],y[:,j]))
    left,right=bs;rr=X.prodconst(right,C.T)
    return smul(left,rr).sum(axis=1)
def pick(j,i,th,fi,direct,order=(3,6,4,5)):
    trips=list(combinations(range(6),3));result=[[fmpq(0),fmpq(0)] for r in range(2)]
    with ring(j,order) as meta:
        L,R,rf,pre,s=cut.frame(j,i,4,th,XI,FLAGS[fi],direct)
        z,dz=triplets(L,R)
        masses={(a,b):J.const(cut.mass(L[:,2*a:2*a+2],L[:,2*b:2*b+2])) for a,b in combinations(range(6),2)}
        ds=[]
        for a,S in enumerate(trips[:10]):
            T=tuple(k for k in range(6) if k not in S);m1,m2=[[masses[p] for p in combinations(u,2)] for u in (S,T)]
            m=sum(m1);assert m==sum(m2)
            src=sum(2*prod(v)-m*sum(x*y for x,y in combinations(v,2)) for v in (m1,m2))
            ds.append((a,trips.index(T),m,-J.const(pre)*src/4))
        for r in (0,1):
            for sp,name in ((3,'psi'),(4,'lowgrav' if j==3 else 'grav')):
                data=probe(r,name+str(j-3),2)
                if data is None:continue
                words,pp,C,dc=data;Z,dw,fac=wordminors(j,i,rf,s,words,2)
                if not np.any(Z):continue
                f=J.const(fac)**4;den=dc*(dw*dz)**4
                vv=[current(Z,pp,C,p)+current(Z,pp,C,star(p)) for p in z.transpose(1,0,2)]
                v=fmpq(0)
                for a,b,m,kappa in ds:
                    n=vv[a]+vv[b]
                    if not np.any(n):continue
                    k=kappa*f;pref=np.array(k.v,dtype=object)
                    nm=smul(n,pref);v+=quotient(nm,m,(sp-2,*meta['box'][1:]),meta)/den
                result[r][sp-3]=v
    return result
if __name__=='__main__':
    j,i,th=map(int,sys.argv[1:4]);fi=0;d=af.shortlist(j,th,fi);out=pick(j,i,th,fi,d)
    print([[str(z) for z in q] for q in out],flush=True)
