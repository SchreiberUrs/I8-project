"""Test the eight-plane angular transfer on two independent loop directions.

The direct side differentiates normalized projected normal Wick moments. The
right side confines the two transverse vectors to a plane with Gram law W_3.
Positive even Spin(3) types are compared before Schwinger integration.
"""
from fractions import Fraction as F
from functools import cache
from math import comb, prod
from time import perf_counter
from pathlib import Path
import json
import physical_gravitino_cut
from flint import fmpz_mpoly_ctx

def controls():
    root = Path(__file__).resolve().parents[1]
    if any((p/k).exists() for p in (root, root.parent) for k in ('STOP', 'PAUSE')):
        raise SystemExit('control file')

def odd(n):
    return prod(range(1, n+1, 2))

def rising2(nu, k):
    return prod(nu+2*j for j in range(k))

@cache
def normal_moment(a,b,c,nu):
    # Independent radii and their relative angle in nu dimensions.
    if c%2:
        return 0
    h=c//2
    return odd(c-1)*rising2(nu+h*2,a)*rising2(nu,b+h)

def expectation(poly,nu):
    return sum(int(v)*odd(i-1)*odd(j-1)*normal_moment(a,b,c,nu)
               for powers,v in poly.terms()
               for i,j,a,b,c in [tuple(map(int,powers))] if not (i%2 or j%2))

def gram_expect(poly):
    return sum(int(v)*normal_moment(int(a),int(b),int(c),3) for (a,b,c),v in poly.terms())

def double_derivative_at_two(values):
    # Equally spaced nodes 2,4,...; derivative in the variable (nu-2)/2.
    result=F()
    for j in range(1,len(values)):
        values=[b-a for a,b in zip(values,values[1:])]
        result+=F((-1)**(j-1)*values[0],j)
    return result

def legendre_int(l):
    return [(-1)**j*comb(l,j)*comb(2*l-2*j,l) for j in range(l//2+1)]

def log_multiplier(l):
    coeff=legendre_int(l)
    # 2 int_0^1 log(x) P_l(x) dx
    z=sum(F(-2*v,2**l*(l-2*i+1)**2) for i,v in enumerate(coeff))
    h=l//2
    assert z==F(2*(-1)**(h+1)*prod(range(2,l-1,2)),odd(l+1))
    p0=F(coeff[-1],2**l)
    # Condition instead on the direction of a single transverse loop vector.
    assert z*p0==F(-2,l*(l+1))
    return z

def check(l, i, j, b):
    # q = X+2Y and p = 3X-Y; integer independent standard X,Y.
    # det Gram(q,p) and q.p powers exercise both routing indices.
    ctx=fmpz_mpoly_ctx.get(('x','y','u','v','w'))
    x,y,u,v,w=ctx.gens()
    U=x*x+u; V=y*y+v; W=x*y+w
    q2=U+4*W+4*V; p2=9*U-6*W+V; qp=3*U+5*W-2*V
    det=49*(U*V-W**2)
    Q=x+2*y
    coeff=legendre_int(l)
    st=perf_counter()
    har=sum((t*Q**(l-2*h)*q2**h for h,t in enumerate(coeff)),ctx.constant(0))
    body=har*det**i*p2**j*qp**b
    d=l//2+2*i+j+b
    seq=[expectation(body,nu) for nu in range(2,2*d+5,2)]
    assert seq[0]==0
    d1=double_derivative_at_two(seq)
    assert double_derivative_at_two(seq[:-1])==d1
    direct_sec=perf_counter()-st
    st=perf_counter()
    mat=fmpz_mpoly_ctx.get(('s','t','h'))
    s,t,h=mat.gens()
    g1=s+4*h+4*t;g2=9*s-6*h+t;g3=3*s+5*h-2*t
    in_plane=coeff[-1]*g1**(l//2)*(49*(s*t-h*h))**i*g2**j*g3**b
    conditional=gram_expect(in_plane)
    prediction=log_multiplier(l)*conditional
    assert d1==prediction and d1, (l,i,j,b,d1,prediction)
    return dict(spin=l,det=i,second_norm=j,mixed=b,normal_pair_degree=d,
                direct=str(d1),conditioned=str(conditional),terms=[len(body),len(in_plane)],
                direct_seconds=direct_sec,transfer_seconds=perf_counter()-st)

def main():
    controls()
    start=perf_counter()
    # Maximum normal-pair degree 12 on A12's ghost-zero measurement.
    rows=[]
    for l in range(2,23,2):
        for i,j,b in ((0,0,0),(0,0,1),(1,0,0),(1,1,1),(2,0,0)):
            if l//2+2*i+j+b<=12:
                controls()
                rows.append(check(l,i,j,b))
    print(json.dumps(dict(checks=len(rows),multipliers={l:str(log_multiplier(l)) for l in range(2,23,2)},
        rows=rows,total_direct_seconds=sum(r['direct_seconds'] for r in rows),
        total_transfer_seconds=sum(r['transfer_seconds'] for r in rows),seconds=perf_counter()-start,
        convention='2 d/d nu at two, compared to the conditional normal Gram at nu=3 times the spin multiplier. Legendre harmonic scaled by 2^ell.'),indent=2))
if __name__=='__main__':main()
