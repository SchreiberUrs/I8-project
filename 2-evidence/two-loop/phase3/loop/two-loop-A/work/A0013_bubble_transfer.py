"""Independent one-loop angular residue for a full physical+FP bare C bubble.
The right side integrates out its two scalar short propagators and extracts
the UV symbol of the remaining long CS word. It returns the difference when
one of three common polarization axes is tangent or normal to the nine-plane.
"""
import json
from functools import cache
from fractions import Fraction as F
from itertools import product
from math import comb,prod,factorial
from pathlib import Path
from time import perf_counter
import physical_gravitino_cut
from flint import fmpz_mpoly_ctx
from A0012_multiray_cs import longtrace
from A0012_multiray_period import dtype, exp_poly, algebra, project, shifts, oned
from A0013_angular_transfer import controls, legendre_int, rising2, odd

ROOT=Path(__file__).resolve().parent

def half_gamma(x): # Gamma(x)/sqrt(pi), half-odd x
    x=F(x); v=F(1)
    while x>F(1,2):
        x-=1; v*=x
    while x<F(1,2):
        v/=x; x+=1
    return v

BUBBLE=half_gamma(F(-7,2))*half_gamma(F(9,2))**2/(2*half_gamma(F(11,2))*factorial(8))
SHORT=-F(32,3)

def sphere(d,a):
    return rising2(d,a)

@cache
def moments(k,ex,m):
    # Strict moment and polynomial coefficients of C(v)^n conditioned on
    # q_U parallel to n. x=v.n, u=1-x^2; store powers of u.
    if any(j%2 for j in ex):return F(),(F(),)*(m+1)
    sg=dtype(k); h=tuple(z//2 for z in ex)
    v=F(prod(odd(j-1)*s**y for j,s,y in zip(ex,sg,h)),sphere(11,sum(h)+m))
    # The q component orthogonal to C and the k hard axes has dimension 8-k.
    strict=v*sphere(8-k,m)
    poly=tuple(v*comb(m,j)*sphere(6-k,m-j)*sphere(3,j) for j in range(m+1))
    return strict,poly

@cache
def angular_weight(j):
    # For f(x)=(1-x^2)^j, transfer its positive harmonics and take f(n)-f(n_perp).
    v=F()
    for l in range(2,2*j+1,2):
        cc=legendre_int(l)
        coeff=F(2*l+1,2**l)*sum(F(t*comb(j,i)*(-1)**i,l-2*h+2*i+1)
                                  for h,t in enumerate(cc) for i in range(j+1))
        v+=coeff*F(-2,l*(l+1))*(1-F(cc[-1],2**l))
    return v

def eval_terms(k,terms):
    # (powers in tangent axes, exponent of O, signed coefficient).
    a=b=F()
    for ex,m,value in terms:
        strict,poly=moments(k,ex,m)
        a+=int(value)*strict
        b+=int(value)*sum(v*angular_weight(i) for i,v in enumerate(poly))
    return SHORT*BUBBLE*a,SHORT*BUBBLE*b

def ordered_symbol(ps):
    k=len(ps[0]);n=len(ps);states=shifts(ps)
    T,_=longtrace(k,ps,states)
    R=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(k)))
    X=R.gens();sg=dtype(k)
    cap=20-n;D=[R.constant(1)]+[R.constant(0) for _ in range(cap)]
    for p in states[1:-1]:
        a=sum((2*s*q*x for s,q,x in zip(sg,p,X)),R.constant(0))
        b=sum(s*q*q for s,q in zip(sg,p))
        for h in range(1,cap+1):
            D[h]-=a*D[h-1]
            if h>=2:D[h]-=b*D[h-2]
    groups={}
    for powers,v in T.terms():
        *e,B,O=map(int,powers);assert B==0
        g=20-2*n+sum(e)+2*O
        if not 0<=g<=cap:continue
        f=groups.setdefault((g,O),{})
        f[tuple(e)]=int(v)
    ans={}
    for (g,O),f in groups.items():
        tmp=D[g]*R.from_dict(f);ans[O]=ans.get(O,R.constant(0))+tmp
    return [(tuple(map(int,e)),O,int(v)) for O,z in ans.items() for e,v in z.terms()]

def hnum(n):return sum((F(1,i) for i in range(1,n+1)),F())

@cache
def radial_split(k,b,o):
    # C(v) has two tangent and one strict normal axes; exponent b is in C,
    # exponent o in its complement orthogonal to all external momenta.
    v=0;der=F()
    for i in range(b+1):
        for j in range(o+1):
            v0=comb(b,i)*comb(o,j)*sphere(2,b-i)*sphere(7-k,o-j)*sphere(1,i)*sphere(1,j)
            v+=v0;der+=v0*hnum(i+j)
    assert v==sphere(3,b)*sphere(8-k,o)
    return v,der

def normal_split(poly,k):
    sg=dtype(k);data={}
    for powers,value in poly.terms():
        a=tuple(map(int,powers));b,o=a[-2:]
        v,dv=radial_split(k,b,o)
        for xs in product(*(oned(j,s) for j,s in zip(a,sg))):
            key=(tuple(q[0] for q in xs),b+o+sum(q[1] for q in xs))
            w=int(value)*prod(q[2] for q in xs)
            old=data.setdefault(key,[0,F()]);old[0]+=v*w;old[1]+=dv*w
    # The projective integrator uses rational numbers accepted by Fraction.
    return data

def original(ps):
    k=len(ps[0]);states=shifts(ps);R,X,B,O=algebra(k)
    T,_=longtrace(k,ps,states)
    q2=sum((s*x*x for s,x in zip(dtype(k),X)),B+O)
    ret=[]
    for wick in (exp_poly,normal_split):
        high=wick(q2*q2*T,k);low=wick(q2*T,k)
        a,_=project(states,[(0,0,high,-26,0),(0,1,high,F(92,3),0),
            (0,2,high,F(-92,3),0),(1,0,low,F(-1012,3),F(-184,3))])
        ret.append(tuple(F(str(z)) for z in a))
    assert ret[0][0]==ret[1][0]
    return ret[0][0],ret[0][1]-ret[1][1],ret

def main():
    controls();cases=[];st=perf_counter()
    for n in [4,6]:
        inp=json.loads((ROOT/f'A0012-lower-periods-{n}.json').read_bytes())
        ps=[tuple(p) for p in inp['families']['physical']['period']['momenta']]
        for order in (list(range(n)),[1,0,*range(2,n)]):
            p=[ps[i] for i in order];t=perf_counter();direct,delta,full=original(p)
            pt=perf_counter()-t;t=perf_counter()
            terms=ordered_symbol(p);ans=eval_terms(len(p[0]),terms)
            assert ans==(direct,delta),(n,ans,direct,delta)
            if order==list(range(n)):
                ref=json.loads((ROOT/f'A0012-reduced-bubble-period-{n}.json').read_bytes())
                assert str(ref['strict'])==str(direct) and str(ref['normal'])==str(full[0][1])
            cases.append(dict(n=n,rank=len(p[0]),order=order,strict=str(direct),angular_difference=str(delta),
                individual_normal=[str(v[1]) for v in full],terms=len(terms),two_orientations_seconds=pt,
                symbol_seconds=perf_counter()-t))
    print(json.dumps(dict(short=str(SHORT),scalar_bubble_in_pi_units=str(BUBBLE),cases=cases,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
