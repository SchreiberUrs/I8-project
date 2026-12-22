"""Analytically integrated three-edge, determinant-Pauli sector on the actual 5H4psi reading."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import comb,factorial,prod
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat
from A0021_fixture import waves,dot,eta,dual,sources
from A0004_vacuum import half_gamma
from A0004_tensor import radial,rising
from A0013_angular_transfer import controls

def subs(s):
    t=s
    while True:
        yield t
        if not t:return
        t=(t-1)&s
def universal():
    # Sequential massless convolutions in d=11-2eps. half_gamma(k) = Gamma(k+1/2)/sqrt(pi).
    direct=-F(9,4*factorial(9))*half_gamma(4)**2*half_gamma(5)/half_gamma(15)
    check=F();pol=[]
    for j in range(10):
        abc=(1,1,10+j);total=F()
        # Schwinger covariance under the single q_a q_b normal contraction
        # contributes B+C; the 2j copies of (q+k).P contribute (A+B)^j.
        for aa in range(j+1):
            for zz in (0,1):
                ex=(aa,j-aa+1-zz,zz)
                total+=comb(j,aa)*prod(rising(u,x) for u,x in zip(abc,ex))*radial(13+2*j,*(u+x for u,x in zip(abc,ex)))
        tot=F((-1)**(9+j)*comb(9+j,2*j)*2**(2*j)*prod(range(1,2*j,2)),2**(j+1))*total
        pol.append(tot);check+=tot
    assert check==direct,(check,direct)
    return direct,pol
def vol_hessians(hs,kernels=False):
    # All two-open symmetric-index Hessians of sqrt(det(eta+h)/det(eta)).
    hs=[eta@h@eta for h in hs];A=[eta.copy()];V=[F(1)]
    for s in range(1,1<<len(hs)):
        ix=[i for i in range(len(hs)) if s>>i&1]
        A.append(-sum(eta@hs[i]@A[s^(1<<i)] for i in ix))
        i=ix[0];r=s^(1<<i)
        V.append(sum(V[t]*int(np.trace(A[r^t]@hs[i])) for t in subs(r))/2)
    ids=list(combinations_with_replacement(range(11),2));J=np.stack([np.array([[int((i,j) in ((a,b),(b,a))) for j in range(11)] for i in range(11)],dtype=np.int64) for a,b in ids])
    frac=32;assert all((v*frac).denominator==1 for v in V)
    AJ=[np.matmul(a,J) for a in A];tt=[np.trace(x,axis1=1,axis2=2) for x in AJ];Z=[]
    for s in range(len(A)):
        u=np.zeros((66,66),dtype=np.int64)
        for t in subs(s):
            v=AJ[s^t].transpose(0,2,1).reshape(66,121)
            u+=np.outer(tt[t],tt[s^t])-2*AJ[t].reshape(66,121)@v.T
        Z.append(u)
    H=[sum(int(frac*V[t])*Z[s^t] for t in subs(s)) for s in range(len(A))]
    Pi=np.array([[9*(eta[i,k]*eta[j,l]+eta[i,l]*eta[j,k])-2*eta[i,j]*eta[k,l] for k,l in ids] for i,j in ids],dtype=np.int64)
    if kernels:return H,Pi,J,frac
    HP=[z@Pi for z in H];fac=(frac*4*18)**2
    b=lambda a,b:F(sum(int(x)*int(y) for x,y in zip(HP[a].ravel(),HP[b].T.ravel())),fac)
    pair=[b(s,len(A)-1-s) for s in range(len(A))]
    # Independent principal-minor determinant derivatives along two generic symmetric directions.
    rng=np.random.default_rng(328);M=[]
    for i in range(2):
        a=rng.integers(-2,3,(11,11));M.append(a+a.T)
    checks=[]
    from itertools import permutations
    for S in (0,1,3,5,17,31):
        mats=[eta@hs[i] for i in range(len(hs)) if S>>i&1]+[eta@a for a in M]
        @cache
        def cycle(c):
            v=np.eye(11,dtype=np.int64)
            for i in c:v=v@mats[i]
            return int(np.trace(v))
        value=F()
        for perm in permutations(range(len(mats))):
            left=set(range(len(mats)));c=F(1)
            while left:
                v=next(iter(left));u=[]
                while v in left:
                    left.remove(v);u.append(v);v=perm[v]
                c*=F((-1)**(len(u)-1)*cycle(tuple(u)),2)
            value+=c
        coeff=F(sum(int(M[0][i,j])*int(H[S][a,b])*int(M[1][k,l]) for a,(i,j) in enumerate(ids) for b,(k,l) in enumerate(ids)),4*frac)
        assert coeff==value;checks.append(str(coeff))
    return pair,checks
def main():
    controls();st=perf_counter();q,wick=universal();physical=None
    for seed in range(20):
        sample,ps,hs,sp=waves(seed);n=np.eye(11,dtype=np.int64)[4]*2+np.eye(11,dtype=np.int64)[9]
        v=sources(sp,n)
        if not any(v.values()):continue
        V,checks=vol_hessians(hs);rows=[];total=F()
        for ferm,num in v.items():
            a,b,c,d=ferm;sg=(-1)**sum(t>u for j,t in enumerate(ferm) for u in ferm[j+1:])
            for s,w in enumerate(V):
                p=ps[5+a]+ps[5+b]+sum((ps[j] for j in range(5) if s>>j&1),start=ps[0]*0)
                mass=dot(p,p);assert mass
                # Unit preferred normal n/2; weight -2 sees -(n/2)(n/2).
                contribution=-F(sg*num,4)*w*mass**9
                rows.append([list(ferm),s,mass,str(w),str(contribution)])
                total+=contribution
        if total:physical=total;break
    assert physical
    print(json.dumps(dict(units='stripped Pauli tensor of A12, de Donder identity minus trace/9 per metric, coefficient of pi/epsilon in d^dk d^dl/pi^d. Common couplings, identical-line and individual vertex prefactors are factored out.',
        fixture=sample,primitive_bubble_factor=str(q),independent_Wick_Taylor_terms=list(map(str,wick)),
        fermion_pairing_sources={','.join(map(str,k)):str(z) for k,z in v.items()},volume_controls=checks,partitions=rows,
        ordered_endpoint_pairs=len(rows),nonzero_partitions=sum(F(row[-1])!=0 for row in rows),kinematic_sum=str(physical),
        normal_residue=str(q*physical),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

