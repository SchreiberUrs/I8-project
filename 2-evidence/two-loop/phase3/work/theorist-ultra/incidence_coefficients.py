"""Mark the incidence, mixed area and one symplectic shear independently on a finite base."""
from finite_first_exact import productp,sumps,W
from first_shear_orders import np,P,hc,Projection,pivots,inds,pairs,dual,sgn,pf,gz
from shear_dag import evaluate
from itertools import product
from time import monotonic
import sys
def sample(j):
    rng=np.random.default_rng(27409+179*j);f=[]
    for side,T in enumerate(((1,0),(1,1,0))):
        z=[]
        for a in T:
            x=int(rng.integers(1,P));v=int(rng.integers(1,P));q=[0]*4;q[side]=a-x;q[2+side]=x;z.append({tuple(q):v})
        f.append(z)
    A=sumps(*f[0]);u=f[0][-1];B=sumps(sumps(f[1][0],f[1][1]),f[1][2])
    aa=productp(A,A);bb=productp(B,B);bbb=productp(bb,B)
    return {(0,0):(A,B,1),(1,0):(u,bb,pow(2,-1,P)),(0,1):(aa,bb,pow(2,-1,P)),
            (1,1):(productp(A,u),bbb,2*pow(3,-1,P)%P),(2,1):(productp(u,u),productp(bbb,B),pow(4,-1,P))}
def aggregates(samples,tag):
    waves=[];Wv=np.array(W,np.int64)
    for s in samples:
        a,b,m=s[tag];k=[];p=[];c=[]
        for u,aa in a.items():
            for v,bb in b.items():k.append(u);p.append(v);c.append(m*(aa%P)*(bb%P)%P)
        waves.append((k,p,c))
    n=len(samples);l=max(len(u) for u,v,c in waves);K=np.zeros((n,l,4),np.int64);L=K.copy();C=np.zeros((n,l),np.int64)
    for i,(u,v,c) in enumerate(waves):
        m=len(u);K[i,:m]=u;L[i,:m]=v;C[i,:m]=c
    a=K.sum(axis=-1);b=L.sum(axis=-1);X=np.stack([K[:,:,i]*L[:,:,j]-K[:,:,j]*L[:,:,i] for i,j in pairs],axis=-1)%P
    phi=(a[:,:,None]*L-b[:,:,None]*K)%P
    Y=(X*(a+b)[:,:,None]+np.stack([Wv[i]*phi[:,:,j]-Wv[j]*phi[:,:,i] for i,j in pairs],axis=-1))%P
    out=[]
    for x,q in ((X,K+L),(Y,K+L+Wv)):
        ck=np.zeros_like(x);ck[:,:,dual]=x*C[:,:,None]*sgn%P;h={():np.ones_like(C)}
        V=[]
        for d in range(7):
            for I in inds(d):
                if d:h[I]=h[I[:-1]]*q[:,:,I[-1]]%P
            co=np.stack([h[I] for I in inds(d)],axis=1);V.append(co@ck%P)
        out.append(V)
    return out
def config(g,l):
    tags=list(product(range(g+1),range(l+1),range(2)));idx={v:i for i,v in enumerate(tags)};sp=[]
    for t in tags:
        sp.append([(i,idx[tuple(x-y for x,y in zip(t,v))]) for i,v in enumerate(tags) if all(x>=y for x,y in zip(t,v))])
    return tags,idx,sp
def run(n,g,l,save):
    tags,idx,sp=config(g,l);st=monotonic();pr=Projection(P);Z=[];S=[];star=np.array([pf(v,P) for v in gz('local-data')['particular']],np.int64)
    for i in range(0,n,8):
        samples=[sample(j) for j in range(i,min(i+8,n))];N=len(samples);D=[np.zeros((len(tags),N,len(inds(d)),6),np.int64) for d in range(7)]
        for z in samples[0]:
            if z[0]>g or z[1]>l:continue
            vals=aggregates(samples,z)
            for r,v in enumerate(vals):
                for d,t in enumerate(v):D[d][idx[z+(r,)]]=t
        A,y=evaluate(D,P,sp);assert np.array_equal(80*(A@star%P)%P,y)
        Z.append(A);S.append(y*pow(80,-1,P)%P)
        if (i+8)%64==0:print('incidence coefficients',i+8,round(monotonic()-st,1),flush=True)
    A=np.concatenate(Z,axis=1);y=np.concatenate(S,axis=1)
    if save:np.savez_compressed(hc.HERE/('incidence-coefficients-%d-%d.npz'%(g,l)),binary=A.astype(np.uint16),source=y.astype(np.uint16),tags=np.array(tags))
    cols=[]
    for i,t in enumerate(tags):
        b,u=pr.project(A[i]);M=np.column_stack((b,u,y[i]));cols.append(M);p=pivots(M,P)[0]
        print(t,'raw rank',len(pivots(A[i],P)[0]),'upper rank',len(p),'separates',430 in p,flush=True)
    for mask in (list(range(len(tags))),[i for i,t in enumerate(tags) if t[-1]]):
        p=pivots(np.vstack([cols[i] for i in mask]),P)[0];print('pooled',mask,len(p),430 in p,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:4]),'--save' in sys.argv)

