"""Eight-leg ghost-two scalar terminal cohomology on the canonical nonsoft rank-two chart."""
from fractions import Fraction
from math import prod,factorial
import sys
import B5_fourspan_sections
from seven_endpoint_hooks import partitions,denominator
from five_ward_extension import sym_char,ext_std
from rank_two_scalar_edge import slots
def dim(nu,d):
    l=nu+(0,)*(d-len(nu))
    return prod(Fraction(l[i]-l[j]+j-i,j-i) for i in range(d) for j in range(i+1,d))
def cas(nu,d):
    return sum(v*(v+d+1-2*(i+1)) for i,v in enumerate(nu))
def run(d=5):
    # r is the GL3 determinant charge; csum is Casimir_b+Casimir_f on the complementary Cauchy components.
    out=[]
    inputs=[s for T in range(-18,38,2) for s in slots(5,8,2,T)]
    assert not [s for T in range(-18,38,2) for s in slots(5,8,3,T)]
    for s in inputs:
        N,p,r=s['N'],s['p'],s['lam'][0]
        assert s['lam']==(r,)*3 and s['q']==6
        prev=slots(5,8,1,s['T'])
        assert len(prev)==1 and prev[0]['p']==p-1 and prev[0]['lam']==(r+1,r,r-1)
        csum=3*r*(r+d-3)+(6-2*r)*p
        eig0=[nu for nu in partitions(N,parts=d) if 6*p+cas(nu,d)-csum==0]
        # Orthogonality of characters for the exterior-symmetric Euler cycle S_(N-p,1^p).
        vals={nu:0 for nu in eig0}
        for z in partitions(N):
            t=tuple(reversed(z));coef=factorial(N)//denominator(t)*ext_std(t,p)*sym_char((r,)*3,t)
            if coef:
                for nu in eig0:vals[nu]+=coef*sym_char(nu,t)
        for nu,x in vals.items():assert x%factorial(N)==0
        vals={nu:x//factorial(N) for nu,x in vals.items() if x}
        sz=sum(v*dim(nu,d) for nu,v in vals.items())
        print('T',s['T'],'N',N,'p',p,'candidates',len(eig0),'kernel',vals,'dim',sz,flush=True)
        out.append((s['T'],vals,sz))
    return out
if __name__=='__main__':run()
