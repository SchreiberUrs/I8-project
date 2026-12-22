"""Ten physical CS insertions on arbitrary rank-k tangent paths, two physical
Pauli endpoints, full short RS lines. Long Hodge products are contracted on
exterior powers; the independent strict calculation uses short propagator cancellation.
"""
from A0012_multiray_period import *
from itertools import combinations
import json,sys
def bits(I):return sum(1<<i for i in I)
@cache
def parity(a,b):
    return (-1)**sum((b% (1<<i)).bit_count() for i in range(8) if a&(1<<i))
def longtrace(k,p,states):
    N=k+1;dim=8-N;sg=tuple(dtype(k))+(1,);pos=3-sg.count(1);signs=sg+(1,)*pos+(-1,)*(dim-pos)
    assert len(signs)==8 and signs.count(1)==3
    R=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(k))+('u',));zero=R.constant(0);one=R.constant(1)
    vec=R.gens();T=zero;TE=zero;XX=tuple(range(N));ZZ=tuple(range(N,8))
    for z in range(0,min(dim,3)+1):
        if not 0<=3-z<=N or not 0<=3-(dim-z)<=N:continue
        A=bits(ZZ[:z]);init=[bits(j)|A for j in combinations(XX,3-z)]
        M={i:{i:one} for i in init}
        for h,(shift,v) in enumerate(zip(states,p)):
            W={};q=tuple(x+s for x,s in zip(vec,(*shift,0)));v=(*v,0)
            for a,b in combinations(XX,2):
                w=q[a]*v[b]-q[b]*v[a]
                if w:W[1<<a|1<<b]=w
            out={}
            for j,row in M.items():
                for w,val in W.items():
                    if j&w:continue
                    i=255^(j|w);c=parity(w,j)*parity(w|j,i)*prod(s for v,s in enumerate(signs) if i&(1<<v))
                    dest=out.setdefault(i,{});value=val if c==1 else -val
                    for s,vv in row.items():dest[s]=dest.get(s,zero)+value*vv
            M=out
        val=sum((M.get(i,{}).get(i,zero) for i in init),zero)
        T+=comb(dim,z)*val
        if z:TE+=comb(dim-1,z-1)*val
    R,x,B,O=algebra(k)
    def convert(poly):
        d={}
        for u,v in poly.terms():
            a=tuple(map(int,u));assert not a[-1]%2
            d[a[:-1]+(0,a[-1]//2)]=int(v)
        return R.from_dict(d)
    return convert(T),convert(TE)
def run(k):
    t=perf_counter();p=inputs(k);s=shifts(p);R,x,B,O=algebra(k);sg=dtype(k);a,b=4525632,-6811776
    T,Te=longtrace(k,p,s);ct=perf_counter()-t
    q2=sum((a*z*z for a,z in zip(sg,x)),B+O)
    Eq=exp_poly(q2**2*T,k);Es=exp_poly(q2*T,k);Ee=exp_poly(q2*Te,k);gt=perf_counter()-t-ct
    rows=[(0,1,Eq,a+b,0),(0,2,Eq,-(a+b),0),(1,0,Es,-(11*a+4*b),-2*a),(1,0,Ee,0,-2*b)]
    A,count=project(s,rows)
    # After strict loop integration the short RS sum is A(q) times
    # (11a+4b)/40 + 9(a+b)/40 from the two tensor structures.
    reduced,_=project(s,[(0,0,Eq,Q(20*a+13*b,40),0)])
    assert A[0]==reduced[0] and A[1],(A,reduced)
    if k==1:assert A[1]==Q(-2332670581929211964977070657765376,23876248825)/8**5
    return dict(rank=k,momenta=p,metric=sg,strict=str(A[0]),normal_residue=str(A[1]),C_norm2=1,
      trace_polynomial_terms=[len(T.to_dict()),len(Te.to_dict())],gaussian_pairs=[len(Eq),len(Es),len(Ee)],
      counts=count,hodge_seconds=ct,Gaussian_seconds=gt,projective_and_check_seconds=perf_counter()-t-ct-gt)
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1])),indent=2))

