"""Two-loop Wishart derivative on general fixed-momentum complements, compared to the rank-two cosine transform."""
from fractions import Fraction as Q
from functools import cache
from math import comb,prod,factorial
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpz_mpoly_ctx
from A0013_angular_transfer import odd,rising2,double_derivative_at_two,log_multiplier,controls
@cache
def normal(n,i,j,h,k):
    # q=r*(cos,sin), p=z*(cos,sin)+t*(-sin,cos); r^2~chi^2_n, t^2~chi^2_(n-1).
    if (i+j)%2 or (h+k)%2:return Q()
    out=Q()
    for a in range(h+1):
        for b in range(k+1):
            e=a+b;cs=i+h-a+b;sn=j+k-b+a
            if e%2 or cs%2 or sn%2:continue
            out+=Q(comb(h,a)*comb(k,b)*(-1)**a*odd(cs-1)*odd(sn-1)*odd(h+k-e-1)*rising2(n-1,e//2),
                  rising2(2,(cs+sn)//2))
    return out*rising2(n,(i+j)//2)
R=fmpz_mpoly_ctx.get(('a','b','c','d','A','B','C','D'));t1,t2,t3,t4,n1,n2,n3,n4=R.gens()
@cache
def P(i,j):
    x,y,z,w=t1+n1,t2+n2,t3+n3,t4+n4
    q=x**(i-j)*(x*w-y*z)**j;data=[]
    for power,coef in q.terms():
        a,b,c,d,e,f,g,h=map(int,power)
        if (a|b|c|d)%2 or (e+f+g+h)%2:continue
        z=int(coef)*odd(a-1)*odd(b-1)*odd(c-1)*odd(d-1)*(-1)**((e+f+g+h)//2)
        data.append(((e,f,g,h),z,not (a+b+c+d)))
    return data
def poch(q,n):return prod(q+j for j in range(n))
def spectrum(n,a,b):
    A,B=a//2,b//2
    return Q((-1)**(A+B+1)*factorial(A-1))*poch(Q(-1,2),B)/(poch(Q(n,2),A)*poch(Q(n-1,2),B))
def direct(a,b):
    ls=P(a,b);vals=[sum((v*normal(n,*k) for k,v,f in ls),Q()) for n in range(2,2*(a+b+3)+1,2)]
    assert not vals[0]
    z=double_derivative_at_two(vals);assert z==double_derivative_at_two(vals[:-1])
    return z,ls
def main():
    controls();st=perf_counter();out=[]
    for a in range(2,13,2):
        for b in range(0,a+1,2):
            z,ls=direct(a,b);assert z
            for n in (4,5,6,7,8):
                c=sum((v*normal(n,*k) for k,v,flat in ls if flat),Q())
                mu=spectrum(n,a,b);assert z==mu*c and c,(n,a,b,z,c,mu)
                out.append([n,a,b,str(z),str(c),str(mu)])
    assert all(spectrum(3,ell,0)==log_multiplier(ell) for ell in range(2,23,2))
    # For even n the conditioned normal average is just the ordinary two-dimensional Gaussian times a determinant power.
    tests=[]
    A,B,C,D=n1,n2,n3,n4
    for n in (4,6,8):
        f=(A*D-B*C)**(n-2)
        for i,j,h,k in [(0,0,0,0),(4,0,2,0),(2,2,1,3),(1,1,1,1),(0,2,2,2)]:
            def ev(pol):
                return sum(int(v)*prod(odd(int(i)-1) for i in powers[4:]) for powers,v in pol.terms() if not any(int(x)%2 for x in powers[4:]))
            d=Q(ev(f*A**i*B**j*C**h*D**k),ev(f));v=normal(n,i,j,h,k);assert d==v
            tests.append([n,i,j,h,k,str(v)])
    print(json.dumps(dict(multipliers=out,all_symbolic_direct_comparisons=len(out),determinant_gaussian_controls=tests,
        normalization='2 partial_nu at two on a nonconstant spherical harmonic. Condition the two transverse vectors on the fixed normal two-plane with Gram law W_k (k=11-r), then multiply by the printed rational. For k even the Gram transfer equals the two-dimensional Gaussian with determinant^(k-2), normalized by its Gaussian mean.',
        reference='Olafsson, Pasquale, Rubin, arXiv:1209.1822, Theorem 6.6; relative to the constant spectrum, then 2 partial_lambda at zero.',seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
