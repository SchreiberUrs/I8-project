"""Ten CS insertions on a three-form path with two full bare Rarita paths and
two physical Pauli endpoints. Exact projective normal derivative at collinear
tangent momenta; separately checks the full 165 by 352 contractions.
"""
from A0012_fp_chain import *
def axes():
    e=lambda i:unit(11,i)
    p=e(10);u=[add(e(i),e(i+5)) for i in range(4)]
    C=vec(u[0])
    for x in u[1:3]:C=exterior(C,vec(x))
    return p,u,C
def spin_factors():
    e=lambda i:unit(11,i)
    p,u,C=axes();M=pmat(exterior(vec(p),C))
    def probe(k,l):return Q(tracepair(M@rawN(k),M@rawN(l)),8)
    a=probe(e(3),e(8));b=probe(p,p)-a
    k,l=add(p,e(1),e(3)),add(e(1),e(6),e(8),p)
    pr=inner(k,p)*inner(l,p)+sum(Q(inner(k,v)*inner(l,v),2) for v in u[:3])
    assert probe(k,l)==a*inner(k,l)+b*pr
    return a,b
def cs_test(a,b):
    e=lambda i:unit(11,i)
    p,u,C=axes();q=add(p,u[0],u[3]);k=add(p,e(1),e(3));l=add(p,e(6),e(8))
    J=free()[0]@rawCS(C,q,p);M=free()[0]
    for i in range(10):M=multiply(J,M)
    M=M.tocoo();N,L=rawN(k),rawN(l)
    PA=[pmat(exterior(vec(q),{i:1})) for i in M3]
    left=[multiply(x,N) for x in PA];right=[multiply(x,L) for x in PA]
    z=sum(int(v)*tracepair(left[i],right[j]) for i,j,v in zip(M.row,M.col,M.data) if v)
    ko=inner(k,l)-inner(k,p)*inner(l,p)-sum(Q(inner(k,v)*inner(l,v),2) for v in u[:3])
    proj=ko-Q(inner(k,u[3])*inner(l,u[3]),2)
    oracle=(8*2)**5*(20*a*inner(q,q)*inner(k,l)+b*(20*inner(q,k)*inner(q,l)+10*inner(q,q)*proj))
    assert z==oracle and z!=0,(z,oracle)
    return str(z),J.nnz,len(M.data)
def run(weights):
    t=perf_counter();a,b=spin_factors();verify=cs_test(a,b);built=perf_counter()-t
    states=[0]
    for w in weights:states.append(states[-1]+w)
    assert states[-1]==0 and len(weights)==10
    R=fmpz_mpoly_ctx.get(('along','three','complement'));X,B,O=R.gens();q2=X**2+B+O
    Eq=expectation(q2**2*O**5);Es=expectation(q2*O**5);M=dirichlet(states)
    Ar=[(1,20*(a+b),0),(2,-20*(a+b),0)]
    Br=[(0,-(220*a+80*b),-(40*a+20*b))]
    A,n=period(Eq,Es,M,len(states),0,0,coefficients=(Ar,Br))
    # Independent ordinary scalar-bubble reduction using cancellation of k^2, l^2
    # and the transverse projector on the six-space at strict dimension eleven.
    D,_=period(Eq,Es,M,len(states),0,0,coefficients=([(0,10*a+Q(13,2)*b,0)],[]))
    assert A[0]==D[0] and A[1]!=0,(A,D)
    f=8**5*prod(weights)
    return dict(family='physical CS^10 long C line, two Pauli endpoints, two bare complete RS numerators',weights=weights,
      spin_invariants=[str(a),str(b)],direct_sewn_trace=verify,strict_residue=str(A[0]*f),strict_reduced=str(D[0]*f),
      normal_projective_residue=str(A[1]*f),projective_keys=projective.cache_info().currsize,contributions=n,
      setup_and_independent_matrix_seconds=built,remaining_exact_period_seconds=perf_counter()-t-built,
      convention='full 11D physical internal lines, two RS numerators multiplied by 81, CS and Pauli action constants and signs stripped; p^2=1 and C norm^2=8; projective pi coefficient')
if __name__=='__main__':print(json.dumps(run([1,3,4,5,7,9,-2,-3,-8,-16]),indent=2))

