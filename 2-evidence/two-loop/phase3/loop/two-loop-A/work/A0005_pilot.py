"""Six terminal Fischer functionals for the seven-leg rank-two pilot.
Exact sparse polynomials in twelve commuting Y_ai and one exterior theta_ai.
"""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, factorial, prod
from pathlib import Path
import json


def minor(omit):
    cols=[i for i in range(4) if i != omit]
    out={}
    for v in permutations(cols):
        exp=[0]*12
        for a,i in enumerate(v):
            exp[4*a+i]=1
        sign=(-1)**(omit+sum(x>y for u,x in enumerate(v) for y in v[u+1:]))
        out[tuple(exp)]=sign
    return out


def wedge_minor_derivatives(i,j):
    terms=defaultdict(int)
    for z,w,sign in ((i,j,1),(j,i,-1)):
        for v,cv in minor(z).items():
            for u,cu in minor(w).items():
                for t,power in enumerate(u):
                    if power:
                        exp=[m+n for m,n in zip(v,u)]
                        exp[t]-=1
                        terms[tuple(exp),t]+=sign*cv*cu*power
    return {k:c for k,c in terms.items() if c}


def annihilator(z,a,b):
    ans=defaultdict(int)
    for (exp,t),c in z.items():
        row,i=divmod(t,4)
        if row==a:
            v=list(exp);v[4*b+i]+=1
            ans[tuple(v)]+=c
    return all(n==0 for n in ans.values())


def label_frame():
    # Standard label representation uses sum-zero vectors and the ordinary S7 metric.
    X=[1,0,1,2,-1,-2,-1]
    Y=[0,1,1,-1,2,-1,-2]
    assert sum(X)==sum(Y)==0
    assert all(X[i]*Y[j]!=X[j]*Y[i] for i,j in combinations(range(7),2))
    basis=[]
    for i in range(3,7):
        v=[0]*7;v[i]=1
        v[2]=1-X[i]-Y[i]
        v[0]=-X[i]-v[2];v[1]=-Y[i]-v[2]
        assert sum(v)==sum(x*y for x,y in zip(X,v))==sum(x*y for x,y in zip(Y,v))==0
        basis.append(v)
    return [X,Y],basis


def main():
    kin,labels=label_frame()
    rows={}
    norms=[]
    for i,j in combinations(range(4),2):
        z=wedge_minor_derivatives(i,j)
        assert z and all(annihilator(z,a,b) for a in range(3) for b in range(3))
        assert all(not (t in rows) for t in z)
        rows.update(z)
        norm=sum(c*c*prod(factorial(q) for q in exp) for (exp,t),c in z.items())
        norms.append([i,j,len(z),norm])
    assert len(set(q[3] for q in norms))==1
    n=8; base=3**n-2**n
    dim=711+14*64
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
         label_rows=kin,dual_residual_basis=labels,six_Fischer_rows=norms,
         raw_Fischer_reads=len(rows),number_of_row_annihilator_checks=54,
         subset_count=2**n,ordered_binary=3**n,dressed_inverse=base,
         reuse_one_route=base+4*3**n,three_routes=3*base+4*3**n,
         nominal_full_quantum_dim=dim,nominal_dense_hessian=dim**2,nominal_dense_cubic=dim**3,
         strict_physical_quantum_dim=711+14*32,bare_polarization_entries=32*256**7,
         full_unconstrained_normal_monomials=comb(32+11-1,11)),indent=2))


if __name__=='__main__':
    main()
