"""Noncollinear FP normal-Wick kernel with rank-k tangent momenta and common C."""
from A0012_multiray_period import *
from A0012_fp_chain import parity
import json,sys
@cache
def sign(a,i):return (-1)**((a>>(i+1)).bit_count())
def right(A,V,norm,zero):
    T={}
    for m,w in A.items():
        for i,v in enumerate(V):
            if not v:continue
            b=1<<i;term=w*v*sign(m,i)
            if m&b:term*=norm[i]
            T[m^b]=T.get(m^b,zero)+term
    return {i:v for i,v in T.items() if v}
def run(k):
    t=perf_counter();p=inputs(k);s=shifts(p);R,x,B,O=algebra(k);sg=dtype(k)
    n=tuple(sg)+(B,O);A={0:R.constant(1)};zero=R.constant(0)
    for i,(v,shift) in enumerate(zip(p,s[1:])):
        A=right(A,(*v,0,0),n,zero)
        c=1 if i%2 else -1
        # J_C anticommutes with each p and J_C^2=-1, cancelling the pairwise signs.
        A=right(A,tuple(c*(j+y) for j,y in zip(x,shift))+(1,c),n,zero)
    q2=sum((a*z*z for a,z in zip(sg,x)),B+O)
    poly=q2*A[0];high=q2*poly;Et=exp_poly(high,k);Es=exp_poly(poly,k);primed=perf_counter()-t
    a,b=1536,-5376
    rows=[(0,2,Et,a+b,0),(0,3,Et,-a-b,0),(1,0,Es,11*a+b,2*a),(1,1,Es,-13*(a+b),-2*(a+b))]
    result,count=project(s,rows);ordinary,_=project(s,[(0,0,Et,Q(b,4),0)])
    assert result[0]==ordinary[0] and result[1]
    if k==1:assert result[1]==Q(4190403148428506842897748760461312,7521018379875)/8**5
    return dict(rank=k,weights=p,metric=sg,strict=str(result[0]),normal_residue=str(result[1]),C_norm2=1,
       long_terms=[len(f.to_dict()) for f in (high,poly)],gaussian_pairs=[len(Et),len(Es)],counts=count,
       numerator_and_Gaussian_seconds=primed,projective_and_check_seconds=perf_counter()-t-primed)
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1])),indent=2))

