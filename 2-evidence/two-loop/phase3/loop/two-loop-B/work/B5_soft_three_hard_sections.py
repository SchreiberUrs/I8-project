"""Hard-pair connecting symbols on every nonzero minimal four-origin sector."""
from B5_soft_hard_section_replay import *
from itertools import product,permutations
def three(p,L,alphas):
    # p is rows x 3 labels x 2 axes; L is rows x 4 dual rows x 2 axes.
    v=np.einsum('rla,rsa->rls',p,L)%P
    mons=list(product(*(range(k+1) for k in alphas)));out=np.zeros((len(p),len(mons)),np.int64)
    for a,b,c in permutations(range(3)):
        pre=[[v[:,a,s]**j%P*(v[:,b,s]**(k-j)%P)%P for j in range(k+1)] for s,k in enumerate(alphas)]
        for col,m in enumerate(mons):
            z=1
            for s,h in enumerate(m):z=z*pre[s][h]%P
            out[:,col]+=z
    return out%P
def run(ks):
    alpha=tuple(3-k for k in ks);D=2*sum(ks)//3
    rng=np.random.default_rng(4123);n=130
    p=rng.integers(0,P,(n,4,2));p[:,-1]=-p[:,:-1].sum(axis=1);p%=P
    L=rng.integers(0,P,(n,4,2));t=p[:,:3].copy();t[:,-1]=-t[:,:-1].sum(axis=1);t%=P
    src=three(t,L,alpha);_,cs,_=rr(src,P);out=np.zeros((n,len(cs)),np.int64)
    def br(i,j):return (p[:,i,0]*p[:,j,1]-p[:,i,1]*p[:,j,0])%P
    for i,j in combinations(range(4),2):
        k,l=[a for a in range(4) if a not in (i,j)]
        f=np.stack((p[:,i]+p[:,j],p[:,k],p[:,l]),axis=1)%P
        q=br(k,l);power=np.ones(n,np.int64)
        for _ in range(D-1):power=power*q%P
        out+=((-1)**(i+j)*br(i,j)*power%P)[:,None]*three(f,L,alpha)[:,cs]
    ci=cert(src[:,cs]);co=cert(out%P)
    # Projecting Sym^alpha(E) onto S3 is exact over Q.
    def ch(k,a,b):
        u,v=1,a
        for _ in range(k):u,v=v,a*v-b*u
        return u
    dim0=sum(z*prod(ch(k,a,b) for k in alpha) for z,a,b in [(1,2,1),(3,0,-1),(2,-1,1)])//6
    assert len(cs)==dim0
    print(ks,'S3 source',ci,'hard sum',co,flush=True)
    return dim0,co[0]
if __name__=='__main__':
    for k in ((2,2,1,1),(3,1,1,1),(3,2,1,0),(3,3,0,0),(3,3,3,0),(3,3,2,1),(3,2,2,2)):run(k)

