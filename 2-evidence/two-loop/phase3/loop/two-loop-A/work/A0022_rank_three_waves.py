"""Rational ordinary rank-three kinematics, mixed cyclic SU(SY) vacua and hard-flux ranks."""
from itertools import combinations
from random import Random
from time import perf_counter
from functools import cache
import json
import A0021_mixed_vacua as prev
from A0013_angular_transfer import controls
import numpy as np
from flint import fmpq_mat,fmpz_mat
def point(n,seed):
    rng=Random(seed)
    t=list(range(2,n-1))+[-1,0,1]
    for k in range(500):
        d=[rng.randint(-3,3) for j in t[:-3]]
        a,b,c=[sum(v*x**j for x,v in zip(t,d)) for j in range(3)]
        assert (b-c)%2==0
        d+= [(b-c)//2,c-a,(-c-b)//2]
        if not all(d):continue
        ps=[np.array([v,v*x,0,0,0,v*x*x,-v*x,0,0,0,0],np.int64) for x,v in zip(t,d)]
        assert not np.any(sum(ps)) and all(not prev.dot(p,p) for p in ps)
        masses=[prev.dot(q,q) for z in range(2,n-1) for sub in combinations(ps[:-1],z) for q in [sum(sub)]]
        if not all(masses):continue
        assert fmpq_mat([p.tolist() for p in ps]).rank()==3
        return ps,masses
    raise ValueError(n)
def test(ps):
    g=prev.gammas();dual=prev.DUAL
    Z=np.zeros((32,32),np.int64)
    def slash(p):return sum((int(v)*a for v,a in zip(p,g) if v),Z.copy())
    def rank(v):return fmpq_mat(v.tolist()).rank()
    blocks=[];flux=[]
    for p,kind in zip(ps,['C+','C-','H+','H-']):
        if kind.startswith('H'):
            j=4 if kind=='H+' else 9
            D=[g[j]@slash(p) if i==j else Z for i in range(11)]
        else:
            axes=(2,3,4) if kind=='C+' else (7,8,9)
            vcols=[p,*[np.eye(11,dtype=np.int64)[j] for j in axes]]
            sls=list(map(slash,vcols));F=sls[0]@sls[1]@sls[2]@sls[3]
            assert rank(F)==2 and not np.any(F@F)
            D=[]
            for i in range(11):
                it=Z.copy()
                for l,b in enumerate(vcols):
                    if b[i]:
                        T=np.eye(32,dtype=np.int64)
                        for j,u in enumerate(sls):
                            if j!=l:T=T@u
                        it+=int(b[i])*(-1)**l*T
                D.append(g[dual[i]]@F-3*it)
            flux.append(F)
        s=next(i for i,b in enumerate(p) if b)
        A=np.concatenate([int(p[s])*D[i]-int(p[i])*D[s] for i in range(11) if i!=s])
        M=fmpq_mat(A.T.tolist()).rref()[0]
        piv=[next(i for i in range(M.ncols()) if M[j,i]) for j in range(M.nrows()) if any(M[j,i] for i in range(M.ncols()))]
        assert len(piv)==8;blocks.append(A[piv])
    v=int(fmpz_mat(np.concatenate(blocks).tolist()).det());assert v
    return str(v),[rank(f) for f in flux],[rank(flux[i]@flux[1-i]) for i in range(2)]
def main():
    controls();st=perf_counter();cases=[]
    for n in range(5,10):
        for seed in (128,622):
            ps,m=point(n,seed);det,r,s=test(ps)
            cases.append(dict(n=n,seed=seed,momenta=[p.tolist() for p in ps],all_cuts=len(m),minimum_absolute_mass=int(min(map(abs,m))),
                 quartet_minor=det,each_creation_rank=8,hard_flux_ranks=r,paired_flux_ranks=s))
    print(json.dumps(dict(cases=cases,all_cuts=sum(r['all_cuts'] for r in cases),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

