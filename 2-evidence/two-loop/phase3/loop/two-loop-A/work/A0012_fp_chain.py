"""A complete unmarked thirteen-edge normal-Wick kernel on ten distinct C waves.
All external momenta are tangent and collinear; the C polarization is the same
decomposable form on three transverse tangent axes. No shifts within the long
path are identified by assumption. The two short lines are an FP spinor and C.
"""
from A0012_unmarked_sunset import *
from A0004_tensor import rising
from collections import defaultdict
from math import comb
@cache
def parity(i,j):
    return (-1)**sum((j% (1<<k)).bit_count() for k in range(3) if i&(1<<k))
def long_poly(shifts):
    R=fmpz_mpoly_ctx.get(('along','three','complement'));X,B,O=R.gens()
    A={0:R.constant(1)};norm=[R.constant(1),B,O]
    for i,shift in enumerate(shifts[1:]):
        s=(-1 if i%2==0 else 1)
        # X_F slash(q+p_i) X_F^-1 reflects the four-plane of F on alternating legs.
        op=(s*(X+shift),R.constant(s),R.constant(1));M={}
        for m,f in A.items():
            for k,v in enumerate(op):
                b=1<<k;z=f*v*parity(m,b)
                if m&b:z*=norm[k]
                M[m^b]=M.get(m^b,R.constant(0))+z
        A=M
    q2=X**2+B+O
    return q2*A[0],q2*q2*A[0]
def expectation(poly):
    # degree in means, variance pairs -> strict coefficient, 2*d/dd coefficient
    D=defaultdict(lambda:[Q(0),Q(0)])
    for u,v in poly.terms():
        a,b,o=map(int,u);v=int(v)
        radial3=prod(3+2*i for i in range(b));radial7=prod(7+2*i for i in range(o))
        deriv=sum((Q(2,7+2*i) for i in range(o)),Q(0))
        for z in range(a//2+1):
            e=a-2*z;r=z+b+o
            w=v*comb(a,2*z)*prod(range(1,2*z,2))*radial3*radial7
            D[e,r][0]+=w;D[e,r][1]+=w*deriv
    return D
def dirichlet(states,degree=24):
    hh={(0,0):1}
    for s in states:
        out={}
        for d in range(degree+1):
            for e in range(d+1):
                v=d-e
                w=hh.get((e,v),0)+s*out.get((e-1,v),0)+s*s*out.get((e,v-1),0)
                if w:out[e,v]=w
        hh=out
    return {(e,v):Q(z*factorial(e)*factorial(v),rising(len(states),e+v)) for (e,v),z in hh.items()}
@cache
def projective(lines,j,e,rq,v,h):
    # a+b=1; t=b/(a+b); c long path; exponent t^v; h powers of c^2 mean^2 in F.
    u=lines+e+j+h;w=Q(11,2)+rq+e+h;z=w-u
    a,b=1+v-z,1-z
    assert z.denominator==2 and (a+b).denominator==1 and a+b>0
    return Q(factorial(u-1)*gh(z)*gh(a)*gh(b),2*gh(w)*factorial(int(a+b)-1)*factorial(lines-1))
def period(Eq,Es,M,lines,alpha,beta,collapse=False,coefficients=None):
    # alpha and beta are coefficients of r^2 slash(s) and (r.s) slash(r).
    # At fixed q, r=tq+zeta, s=(1-t)q-zeta. Short covariance 1/(2(a+b)).
    Ar=[(2,alpha+beta,0),(3,-alpha-beta,0)]
    Br=[(0,11*alpha+beta,2*alpha),(1,-13*alpha-13*beta,-2*(alpha+beta))]
    if collapse:Ar=[(0,Q(1,4),0)];Br=[]
    if coefficients is not None:Ar,Br=coefficients
    ans=[Q(0),Q(0)];records=defaultdict(lambda:[Q(0),Q(0)])
    for pair,D,tpoly in ((0,Eq,Ar),(1,Es,Br)):
        for (e,r),(w,dw) in D.items():
            j=11-(lines+2)+r+pair
            if j<0:continue
            for v,m,dm in tpoly:
                for h in range(j+1):
                    z=M.get((e+2*h,j-h),0)
                    if not z:continue
                    coeff=Q((-1)**(e+h+j)*comb(j,h),factorial(j)*2**(r+pair))*z
                    rec=records[j,e,r,pair,v,h]
                    rec[0]+=coeff*w*m;rec[1]+=coeff*(dw*m+w*dm)
    for (j,e,r,pair,v,h),(x,y) in records.items():
        s=projective(lines,j,e,r,v,h);ans[0]+=x*s;ans[1]+=y*s
    return ans,len(records)
def matrix_test(weights,states,poly):
    # Use actual 32 x 32 Clifford matrices on a Witt sample with p^2=1,
    # three transverse vectors of norm two. X_F^2=8, one antipodal pair per X_F^2.
    E=lambda i:unit(11,i)
    tangent=[add(E(i),E(i+5)) for i in range(3)]
    form0=vec(E(10))
    for u in tangent:form0=exterior(form0,vec(u))
    X=sum((v*gamma4(m) for m,v in form0.items()),csr_matrix((32,32),dtype=np.int64))
    I=eye(32,format='csr',dtype=np.int64)
    assert (X@X-8*I).nnz==0
    q=add(scale(2,E(10)),tangent[0],E(3),E(8))
    # Balanced integer limbs avoid overflow on generic large partial sums.
    mat=zm(slash(q)@slash(q))
    for w,p in zip(weights,states[1:]):
        mat=zmul(mat,zm((w*X)@slash(add(q,scale(p,E(10))))))
    check=zpair(mat,zm(I))
    val=sum(int(v)*2**int(a)*2**int(b)*2**int(o) for (a,b,o),v in poly.terms())
    assert check==32*8**(len(weights)//2)*prod(weights)*val
    return check
def run(weights):
    assert sum(weights)==0 and len(weights)%2==0
    t=perf_counter();states=[0]
    for w in weights:states.append(states[-1]+w)
    pol,high=long_poly(states);truth=matrix_test(weights,states,pol)
    Es,Eq=expectation(pol),expectation(high);M=dirichlet(states)
    A,n=period(Eq,Es,M,len(states),1,0);B,m=period(Eq,Es,M,len(states),0,1)
    reduced,_=period(Eq,Es,M,len(states),0,0,True)
    assert A[0]==0 and B[0]==reduced[0],(A,B,reduced)
    data=json.loads((TRACK/'work/A0012-unmarked-sunset.json').read_bytes())
    alpha,beta=data['alpha'][1],data['beta'][1] # Already include base spin trace 32.
    f=8**(len(weights)//2)*prod(weights)
    ans=f*(alpha*A[1]+beta*B[1])
    return dict(external_weights=weights,partial_shifts=states,long_lines=len(states),normal_projective_residue=str(ans),
      alpha_beta=[alpha,beta],normal_projective_basis=[str(A[1]),str(B[1])],strict_basis=[str(A[0]),str(B[0])],strict_reduced_bubble=str(reduced[0]),
      dirichlet_moments=len(M),projective_keys=projective.cache_info().currsize,
      long_clifford_terms=[len(pol.to_dict()),len(high.to_dict())],num_pair_moment_records=[len(Eq),len(Es)],beta_contributions=[n,m],
      direct_gamma_trace=str(truth),seconds=perf_counter()-t,
      scope='one ordered commuting-SUSY FP cycle ten flux vertices on the long path, two flux endpoints, bare form and ghost short lines; external off-shell tangent collinear C waves; common action factors, automorphisms and loop signs stripped')
if __name__=='__main__':
    print(json.dumps(run([1,3,4,5,7,9,-2,-3,-8,-16]),indent=2))

