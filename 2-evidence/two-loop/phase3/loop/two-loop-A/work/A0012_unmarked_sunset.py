"""Projective 2-normal derivative on conformal-H Pauli and SUSY-FP sunsets.
Two endpoint metric derivatives of arbitrary positive order inject +/-p at
the endpoints. All loop components propagate. Overall action units stripped.
"""
from A0012_pauli_metric_split import pmat
from A0012_integer_jets import *
from A0004_tensor import radial
from A0004_vacuum import half_gamma
from flint import fmpz_mpoly_ctx
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial,prod
@cache
def gamma4(m):
    rr=[];cc=[];vv=[]
    for b in range(32):
        for a,v in G['blade_basis'](m,b).items():
            rr.append(a);cc.append(b);vv.append(int(v))
    return csr(rr,cc,vv,(32,32))
def slash(k):
    return sum((int(v)*a for a,v in zip(free()[1],k) if v),csr_matrix((32,32),dtype=np.int64))
def inner(k,l):
    return sum(x*l[G['dual'](i)] for i,x in enumerate(k))
def multiply(A,B):
    assert A.shape[1]*bound(A)*bound(B)<2**62
    return A@B
def tracepair(A,B):
    U=A.multiply(B.T);assert U.nnz*bound(A)*bound(B)<2**62
    return int(U.sum())
def coefficient(r,k,l):
    p=perf_counter();C=free()[0].tocsc();N,L=rawN(k),rawN(l);K,T=slash(k),slash(l)
    D=[];X=[]
    for m in M3:
        f=exterior(vec(r),{m:1});D.append(pmat(f))
        X.append(sum((v*gamma4(a) for a,v in f.items()),csr_matrix((32,32),dtype=np.int64)))
    physical=0;ghost=0
    for i in range(165):
        o=int(C.indices[C.indptr[i]]);v=int(C.data[C.indptr[i]])
        physical+=v*tracepair(multiply(D[i],N),multiply(D[o],L))
        ghost+=v*tracepair(multiply(X[i],K),multiply(X[o],T))
    return (physical,ghost),perf_counter()-p
def vectors():
    e=lambda i:unit(11,i)
    yield e(10),e(0),e(5)
    yield e(10),e(10),e(10)
    yield add(e(0),e(5),e(10)),add(e(1),e(5)),add(e(6),e(10))
    yield add(scale(2,e(4)),e(9),e(10)),add(e(4),e(2)),add(e(9),e(7),e(10))
def gh(x):return half_gamma(int(Q(x)-Q(1,2)))
def beta_integral(D,A,B,C):
    h=Q(D,2);assert A+B+C==D
    # a+b=1, integrate c then t=a/(a+b), with independent gamma betas.
    return Q(gh(h-C)*gh(A+C-h)*gh(B+C-h),2*gh(h)*factorial(A-1)*factorial(B-1)*factorial(C-1))
def residue(indices):
    R=fmpz_mpoly_ctx.get(('a','b','c'));a,b,c=R.gens()
    mean=(b*c,a*c,a*b)
    cov=((b+c,-c,-b),(-c,a+c,-a),(-b,-a,a+b))
    x,y,z,w=indices
    r1=cov[x][y]*mean[z]*mean[w]+cov[z][w]*mean[x]*mean[y]
    # 2*d/dnu of the rank-four Wick contraction at d=11. Cov numerators /2U.
    r2=22*cov[x][y]*cov[z][w]+cov[x][z]*cov[y][w]+cov[x][w]*cov[y][z]
    rows=defaultdict(Q)
    for j,k,P in ((9,Q(1),r1),(10,Q(1,2),r2)):
        for u,v in P.terms():
            abc=tuple(1+j+int(i) for i in u);D=sum(abc);assert D==35
            rows[abc]+=k*(-1)**j*int(v)*prod(factorial(i-1) for i in abc)/factorial(j)
    out=Q(0)
    for abc,v in rows.items():
        a=radial(35,*abc);b=beta_integral(35,*abc);assert a==b
        out+=v*a
    return out,len(rows)
def run():
    t=perf_counter();tests=[]
    for r,k,l in vectors():
        v,dt=coefficient(r,k,l);q=inner(r,r)*inner(k,l),inner(r,k)*inner(r,l)
        tests.append([q,v,dt])
    alpha=tests[0][1];beta=[a-b for a,b in zip(tests[1][1],alpha)]
    for q,v,dt in tests:assert tuple(a*q[0]+b*q[1] for a,b in zip(alpha,beta))==v
    x,n=residue((2,2,0,1));y,m=residue((2,0,2,1))
    # Conformal H: physical Pauli density scales as g^(5/2), FP flux vertex as g^(-3/2).
    return dict(tensor_basis=['r_squared k.l','r.k r.l'],alpha=alpha,beta=beta,tests=tests,rational_scalar_probes=[str(x),str(y)],
       scalar_keys=[n,m],residues_trace_H_one_per_endpoint=[str(s**2*(x*a+y*b)) for a,b,s in zip(alpha,beta,(Q(5,2),Q(-3,2)))],
       families=['physical Pauli/Pauli with 81 times each RS numerator','commuting SUSY FP flux/flux with slash F units'],
       convention='oriented colorless numerator, no loop/statistics/action/aut factors; p^2=1, coefficient of pi times normal derivative; conformal H full 11D polarization and tangent momentum',
       seconds=perf_counter()-t)
if __name__=='__main__':print(json.dumps(run(),indent=2))

