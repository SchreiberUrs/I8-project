"""Exact conserved SL5 positive nine-leg dimensions before the residual Ward equations.

Vectorized Weyl sum on the regular determinant-one order-31 torus. All powers
are reduced after each product, using small primes and signed 64-bit integers.
"""
from itertools import combinations
from math import comb,prod
from time import perf_counter
import json
import numpy as np
from A0012_nine_plane import TRACK
from flint import fmpz

GRID=31
def split_primes():
    x=10000//GRID
    while True:
        q=GRID*x+1;x+=1
        if not fmpz(q).is_prime():continue
        for a in range(2,q):
            w=pow(a,(q-1)//GRID,q)
            if w!=1:
                assert pow(w,GRID,q)==1
                yield q,w
                break
def classes():
    return np.array([v for v in combinations(range(31),5) if sum(v)%GRID==0],dtype=np.int64).T
def symmetric(trace,m,E,p):
    f=[np.zeros((E+1,trace[1].shape[-1]),dtype=np.int64) for d in range(m+1)]
    f[0][0]=1
    for d in range(1,m+1):
        for r in range(1,d+1):
            for e in range(3,E//r+1):
                if np.any(trace[r][e]):
                    shift=e*r
                    f[d][shift:]+=trace[r][e]*f[d-r][:E+1-shift]
        f[d]=f[d]%p*pow(d,-1,p)%p
    return f
def run_mod(X,p,w,m,E,mark=0):
    size=X.shape[1];R=np.array([pow(w,i,p) for i in range(GRID)],dtype=np.int64)
    weyl=np.ones(size,dtype=np.int64)
    K=np.zeros((6,size),dtype=np.int64);K[0]=1
    for i,x in enumerate(X):
        for j,y in enumerate(X):
            if i!=j:weyl=weyl*(1-R[(x-y)%GRID])%p
        for j in reversed(range(1,6)):K[j]=(K[j]-R[x]*K[j-1])%p
    if mark:
        # Exterior parameter character. Contravariant in the same conventions
        # as inserting pieri(lam,mark) in the independent Schur computation.
        weyl=weyl*((-1)**mark)*K[mark]%p
    ts=[{},{}]
    for r in range(1,m+1):
        emax=E//r
        v=np.zeros((emax+1,size),dtype=np.int64);o=v.copy()
        h=np.zeros((emax//2+3,size),dtype=np.int64);h[0]=1
        var=R[(r*X)%GRID];S=var.sum(axis=0)%p;dual=R[(-r*X)%GRID].sum(axis=0)%p
        for z in var:
            for t in range(1,len(h)):h[t]=(h[t]+z*h[t-1])%p
        for e in range(3,emax+1):
            k=e//2
            if e%2:o[e]=(S*h[k+1]-h[k+2])%p
            else:v[e]=((-1 if r%2==0 else 1)*(dual*h[k]-h[k-1]))%p
        ts[0][r]=v;ts[1][r]=o
    V,F=(symmetric(t,m,E,p) for t in ts)
    result=[]
    for b in range(E%2,m+1,2):
        u=m-b;total=np.zeros(size,dtype=np.int64)
        for k in range(6):
            e=E-2*k
            term=(V[u][:e+1]*F[b][e::-1]).sum(axis=0)%p
            total=(total+term*K[k])%p
        result.append(int((total*weyl%p).sum())*pow(GRID**4,-1,p)%p)
    return result
def main():
    X=classes();assert X.shape==(5,5481)
    # At m=9 and E<=44, the other eight slots cost at least 24. Hence a
    # single jet has energy at most 20. Bound the dimensions of the two
    # jet spaces through symmetric degree 12, all possible energy splittings,
    # the two species per slot and a marked bivector. Conservation is a quotient.
    bound=10*comb(44+9,9)*(2*5*comb(16,4))**9
    num=[0]*10;pr=1;records=[]
    for p,w in split_primes():
        t=perf_counter()
        d=run_mod(X,p,w,9,43)
        target=run_mod(X,p,w,9,44,mark=2)
        chk=run_mod(X,p,w,7,29)
        assert chk==[i%p for i in (67,585,497,31)]
        val=d+target
        for i,c in enumerate(val):num[i]+=pr*((c-num[i])*pow(pr%p,-1,p)%p)
        pr*=p;records.append(dict(p=p,w=w,elapsed=perf_counter()-t,source=d,target=target))
        if pr>2*bound:break
    assert all(x<=bound for x in num)
    print(json.dumps(dict(domain_by_forms_1_3_5_7_9=num[:5],domain_total=sum(num[:5]),known_joint_kernel=430,
        independent_residual_Ward_equations=sum(num[:5])-430,target_by_forms_0_2_4_6_8=num[5:],
        target_sum=sum(num[5:]),bounds=str(bound),CRT_modulus=str(pr),records=records),indent=2))
if __name__=="__main__":main()

