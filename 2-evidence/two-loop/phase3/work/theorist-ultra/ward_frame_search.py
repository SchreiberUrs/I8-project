"""Numerical search for a sign-separation witness; only a subsequent exact bound certifies injectivity."""
from bosonic_ward_overlap import basis,np,sys,monotonic
from functools import cache
from pathlib import Path
from itertools import combinations
import json,math
ROOT=Path(__file__).resolve().parent
@cache
def signs(n):
    D=np.arange(1,2**(n-1));sg=np.asarray([(-1)**i.bit_count() for i in range(2**n)])
    return [sg[D[:,None]&np.array([sum(1<<i for i in c) for c in combinations(range(n),r+2)])] for r in range((n-4)//2+1)]
def comp(U):
    n=len(U);K=basis(U[:,:4],U[:,4:])[:(n-4)//2+1]
    C=[b.conj().T[None,:,:]@(w[:,:,None]*b[None,:,:]) for (m,b),w in zip(K,signs(n))]
    return C
def score(U):
    C=comp(U);z=np.max([np.max(abs(np.linalg.eigvalsh(c)),axis=1) for c in C],axis=0)
    return float(sum(z**8))
def run(n,steps,seed,save):
    rng=np.random.default_rng(seed);f=ROOT/('ward-frame-'+str(n)+'.json');U=np.linalg.qr(rng.standard_normal((n,n)))[0]
    if f.exists() and '--continue' in sys.argv:U=np.array(json.loads(f.read_bytes())['frame'])
    norm=score(U);best=norm;Q=U.copy();t0=monotonic()
    for j in range(steps):
        i,k=rng.choice(n,2,replace=False);theta=rng.normal()*[.09,.038,.013,.004][j*4//steps];c,s=math.cos(theta),math.sin(theta);T=U.copy();T[i]=c*U[i]+s*U[k];T[k]=-s*U[i]+c*U[k];v=score(T)
        if v<norm:U=T;norm=v
        if norm<best:best=norm;Q=U.copy()
        if j%200==199:print('step',j+1,'norm sum',best,'seconds',round(monotonic()-t0,1),flush=True)
        if best<.96:break
    if save:f.write_text(json.dumps(dict(frame=Q.tolist(),sum_eighth=best,method='diagnostic floating frame, no exact certificate'))+'\n',encoding='ascii')
    print('final',best,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),'--save' in sys.argv)

