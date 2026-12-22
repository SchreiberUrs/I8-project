"""First response of one marked wave whose frequency coincides with an independently polarized base wave."""
from clebsch_jet_probe import np,hc,inds,lookup,cuts,pairs,dual,sgn,dense
from clebsch_upper_projection import Projection,pivots,gz,pf
from shear_dag import evaluate
from clebsch_fourier_exact import system,flint_types
from lagrangian_exact_detector import primes
from double_poisson_slice import specs
from math import prod
from collections import Counter
from hashlib import sha256
from time import monotonic
import json,sys
def frame(i):
    rng=np.random.default_rng(67273+157*i);h=np.vstack((np.eye(4,dtype=np.int64),rng.choice([-2,-1,1,2],4)))
    a=rng.integers(-2,3,(5,4));a+=np.roll(np.eye(5,4,dtype=np.int64),1,axis=1)
    b=rng.integers(-2,3,4);q=rng.integers(-2,3,4)
    return h,a,b,q
def raw(n,first,mode,tangent=False):
    h,a,b,q=map(np.asarray,zip(*(frame(i) for i in range(first,first+n))))
    if tangent:b=a[:,-1]
    if mode=='radial':q=h[:,-1]
    if mode=='fixed':q=np.ones_like(q)
    def wedge(x,y):
        v=np.stack([x[...,i]*y[...,j]-x[...,j]*y[...,i] for i,j in pairs],axis=-1)
        w=np.zeros_like(v);w[...,dual]=v*sgn;return w
    K=wedge(h,a);V=wedge(h[:,-1],b);B=wedge(q,b)
    powers={():np.ones(h.shape[:2],np.int64)};delta={():np.zeros(n,np.int64)};R=[]
    for d in range(7):
        z=np.zeros((2,n,len(inds(d)),6),np.int64)
        for k,I in enumerate(inds(d)):
            if d:
                A=I[:-1];j=I[-1];powers[I]=powers[A]*h[:,:,j];delta[I]=delta[A]*h[:,-1,j]+powers[A][:,-1]*q[:,j]
            z[0,:,k]=np.einsum('nl,nlk->nk',powers[I],K)
            z[1,:,k]=powers[I][:,-1,None]*B+delta[I][:,None]*V
        R.append(z)
    return R
def roots(D,p):
    R={}
    for d in range(2,7):
        E=np.zeros((2,D[0].shape[1],len(inds(d))),np.int64)
        for j,I in enumerate(inds(d)):
            for X,Y,m in cuts(I):
                if X and Y:
                    a=D[len(X)][:,:,lookup(len(X))[X]];b=D[len(Y)][:,:,lookup(len(Y))[Y]]
                    for k,l in ((0,0),(0,1),(1,0)):
                        E[k+l,:,j]+=m*(a[k]*b[l][:,dual]*sgn).sum(axis=1)
        R[d]=np.stack([dense(v%p*pow(2,-1,p)%p,d) for v in E]).astype(float)
    return R
def mod(D,p):
    D=[v%p for v in D];a,y=evaluate(D,p,proper_roots=roots(D,p));return np.concatenate((a,y[:,:,None]),axis=-1)
def bound(D):
    m=[[max(1,int(abs(v[s]).max())) for v in D] for s in range(2)]
    A,L,R=specs()
    def ctl(ds):
        return prod(m[0][i] for i in ds),sum(prod(m[int(j==k)][i] for k,i in enumerate(ds)) for j in range(len(ds)))
    def block(s):
        ds,r=s;x,y=ctl(list(ds)+[r]);fac=4**(2*len(ds));return x*fac,y*fac
    u=[]
    for ds,r in A:
        u.append(3*4**12*sum(__import__('math').comb(r,v)*ctl(list(ds)+[v,r-v])[1] for v in range(1,r)))
    x,y=block(L);return max(max(u),6*sum(w*(x*block(t)[1]+y*block(t)[0]) for t,w in R.items()))
def run(n,mode,save):
    p=1009;st=monotonic();D=[raw(min(12,n-i),i,mode) for i in range(0,n,12)];a=np.concatenate([mod(q,p) for q in D],axis=1)
    z=json.loads((hc.HERE/'five-frequency-relation.json').read_bytes());co=np.array([int(x)%p for x in z['raw_binary_coefficients']],np.int64);s=int(z['source80_factor'])%p
    assert not np.any((a[0,:,:-1]@co-s*a[0,:,-1])%p);tan=mod(raw(4,0,mode,True),p);assert not np.any((tan[1,:,:-1]@co-s*tan[1,:,-1])%p)
    w=a[1];g=(w[:,:-1]@co-s*w[:,-1])%p;pr=Projection(p);b,u=pr.project(w[:,:-1]);star=np.array([pf(x,p) for x in gz('local-data')['particular']],np.int64)
    assert np.array_equal(80*(w[:,:-1]@star%p)%p,w[:,-1]);c=pivots(np.column_stack((b,u,w[:,-1])),p)[0]
    print('first marked frequency split',mode,n,'raw',len(pivots(w[:,:-1],p)[0]),'projected',len(c),'source adds',430 in c,'five-frequency defect hits',np.count_nonzero(g),'elapsed',round(monotonic()-st,1),flush=True)
    if not save:return
    np.savez_compressed(hc.HERE/('coalescent-'+mode+'-1009.npz'),table=a.astype(np.uint16))
    if 430 not in c:return
    bd=max(map(bound,D));M=1;t=np.zeros_like(w,dtype=object);used=[]
    for h in primes():
        v=np.vstack([mod(q,h)[1] for q in D]);t+=M*np.asarray((v-np.asarray(t%h,np.int64))*pow(M,-1,h)%h,dtype=object);M*=h;used.append(h)
        if M>2*bd:break
    t=np.where(2*t>M,t-M,t);assert np.array_equal(np.asarray(t%p,np.int64),w) and int(abs(t).max())<=bd
    T=system(t[:,:-1],t[:,-1]);R=np.asarray(T%p,np.int64);cols=pivots(R,p)[0];rows=pivots(R[:,cols].T,p)[0];Z,F=flint_types()
    v=F(Z(T[rows][:,cols].tolist()).transpose()).solve(F(Z([[80*int(j==375)] for j in cols])),algorithm='dixon');ni,de=v.numer_denom();ws=[int(ni[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(v*T[r,j] for v,r in zip(ws,rows))==80*de*int(j==375) for j in range(376))
    z=dict(direction=mode,samples=n,support=[r for r in rows if r<n],numerators=[str(v) for v,r in zip(ws,rows) if r<n],auxiliary_rows=[r-n for r in rows if r>=n],auxiliary_numerators=[str(v) for v,r in zip(ws,rows) if r>=n],denominator=str(de),bound=str(bd),CRT_primes=used,checked_columns=376,pins={p.name:h for p,h in hc.PINS.items()})
    (hc.HERE/('coalescent-'+mode+'-exact.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact normalized marked frequency derivative',mode,len(z['support']),'denominator digits',len(str(de)),'elapsed',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],'--save' in sys.argv)

