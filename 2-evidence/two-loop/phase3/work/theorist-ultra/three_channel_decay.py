"""One two-body plus two three-body cuts. Check their non-polynomial cancellation and local coefficients."""
from fractions import Fraction as F
from math import comb,prod,factorial
from pathlib import Path
import hashlib,json,sys
from rooted_compact_cuts import bubble,gammas,harmonic,wick,signed
from ward_single_cut import simple_phase_residue
B=bubble(11);R=simple_phase_residue(11)
def cut_poly(v,h):
    """Polynomial part of v^(16+2h) <(1-x)^(2h)/(1-v+vx)> on the Dalitz interval."""
    base=8+2*h
    P=[F(0)]*4+[F(signed(j)*comb(base,j)) for j in range(base+1)]
    Q=[F(0)]*(len(P)-1)
    for j in range(len(P)-1,0,-1):
        Q[j-1]=P[j]/v
        P[j-1]-=(1-v)*Q[j-1]
    assert P[0]==(1-v)**4/v**(12+2*h)
    beta,t=gammas((F(9,2),9),(F(27,2),));assert t==0
    assert R/beta==B**2/2
    return 2*v**(16+2*h)/beta*sum(co/F(2*i+1) for i,co in enumerate(Q))
def cut(r,h):
    # The two arctangents sum to pi/2. Their common coefficient exactly cancels the real short bubble.
    M=F(wick(h),prod(10+2*j for j in range(h)))*(harmonic(h) if h else 1)
    return -signed(7+h)*M*R*(cut_poly(r,h)+cut_poly(1-r,h))/(4**h)
def direct(r,h):
    J=7+h;c=F(-7,2);val=F()
    for i in range(J+1):
        for j in range(J-i+1):
            k=J-i-j
            m=(1+i+j,1+i+k,c+j+k)
            D,t=gammas(m,(c,sum(m)));assert t==-1
            val+=F(factorial(J),factorial(i)*factorial(j)*factorial(k))*r**(2*j)*(1-r)**(2*k)*D
    return B*F(signed(J)*wick(h),2**(h+1)*factorial(J))*(harmonic(h) if h else 1)*val
def run():
    checks=[];points=0
    for h in range(7):
        J=7+h
        for j in range(J+1):
            r=F(1,3+j)
            u=cut(r,h);v=direct(r,h);assert u==v,(r,h,u,v)
            points+=1
        checks.append(dict(rank=2*h,polynomial_degree_in_r_one_minus_r_at_most=J,
                           value_at_one_third=str(cut(F(1,3),h))))
    here=Path(__file__).resolve().parent
    rc=dict(interpolation_points=points,dimension=11,rank_checks=checks,
            input_sha256={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in
                          (Path(__file__),here/'rooted_compact_cuts.py',here/'ward_single_cut.py')})
    print(json.dumps(rc,indent=2))
    if '--save' in sys.argv:(here/'three-channel-decay.json').write_text(json.dumps(rc,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()
