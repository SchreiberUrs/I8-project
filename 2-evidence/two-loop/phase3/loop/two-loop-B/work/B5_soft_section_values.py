"""Rank of Bose two-plane sections after one soft specialization and its first longitudinal jet."""
import json,sys
import numpy as np
from B5_merge_certificate import A,root,P,det
def flags(count,mode,seed):
    rng=np.random.default_rng(seed)
    r=A.frames(7,4,count,seed)
    for a in r:
        # Label seven is soft. Label six restores conservation.
        a[:2,-2]=(a[:2,-2]+a[:2,-1])%P
        a[:2,-1]=0
        if mode=='hard':
            a[2:,-2]=(a[2:,-2]+a[2:,-1])%P
            a[2:,-1]=0
    return r
def mats(data,pats):
    x,y=A.tabs(data)
    return np.array([A.word(a,e,x,y) for a,e,_ in pats],dtype=np.int64).T
def rank(m):
    _,ci,ri=A.rr(m,P)
    return len(ci),int(det(m[np.ix_(ri,ci)],P)),ri,ci
def main():
    pats=json.loads((root/'B5-ranktwo-merge-minor.json').read_bytes())['source']
    v=mats(flags(65,'all',563913),pats)
    k=flags(63,'hard',633751)
    # A soft deformation p7=t*d and p6 -> p6-t*d. Degree in t <= 16.
    rng=np.random.default_rng(741299);d=rng.integers(0,P,(len(k),2))
    jet=np.zeros((len(k),len(pats)),np.int64)
    # On t=0,...,16 the first derivative stencil c_j=(-1)^(j+1) binom(16,j)/j, with sum c=0.
    from math import comb
    coeff=[(-1)**(j+1)*comb(16,j)*pow(j,-1,P)%P for j in range(1,17)]
    for t,c in enumerate([-sum(coeff)%P,*coeff]):
        z=k.copy();z[:,:2,-1]=t*d%P;z[:,:2,-2]=(z[:,:2,-2]-t*d)%P
        jet=(jet+c*mats(z,pats))%P
    for name,m in [('soft value',v),('hard-r pair first jet',jet),('combined',np.vstack((v,jet)))]:
        sz,d,rs,cs=rank(m)
        print(name,sz,'of 41, minor',d,'rows',rs,'cols',cs,flush=True)
if __name__=='__main__':main()
