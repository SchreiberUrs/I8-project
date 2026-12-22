"""Exact spherical multipliers of log(det_alt/det_main) on Gr(2,4), integrated directly on two triangles."""
from fractions import Fraction as Q
from functools import cache
from math import comb,prod
from pathlib import Path
from hashlib import sha256
import json,sys
ROOT=Path(__file__).resolve().parent
@cache
def H(n):return sum(Q(1,j) for j in range(1,n+1))
@cache
def lower(i,j):
    d=i+j+2
    return -Q(1,d*d*(j+1))-H(j+1)/(d*(j+1))
def coeff(n):return [(-1)**(n-i)*comb(n,i)*comb(n+i,i) for i in range(n+1)]
def numerical(l,m):
    if not m%2:return Q(0)
    # m>0 implies that the constant log(2) drops out in the affine unit-square coordinates.
    return 4*sum(a*b*(lower(i,j)+lower(j,i)) for i,a in enumerate(coeff(l)) for j,b in enumerate(coeff(m)))
def spectral(l,m):
    if not l%2 or not m%2:return Q(0)
    x=l*(l+1);y=m*(m+1)
    return Q(8,(x-y)**2-2*(x+y))
def rising(a,n):return prod(a+j for j in range(n))
def a22(l,m):
    A=(l+m)//2;B=abs(l-m)//2
    from math import factorial
    return Q((-1)**(A+B+1)*factorial(A-1))*rising(-Q(1,2),B)/(rising(Q(2),A)*rising(Q(3,2),B))
def run(save):
    n=16;checks=0;z=[]
    for l in range(n+1):
        for m in range(n+1):
            a=numerical(l,m);b=spectral(l,m);assert a==b
            if a:assert a==-2*a22(l,m)
            if l+m<=10 and a:z.append(dict(self_dual=l,anti_self_dual=m,multiplier=str(b),inverse=str(1/b)))
            checks+=1
    assert len(z)==15 and len(set(v['multiplier'] for v in z))==9
    rec=dict(normalization='log det(G_alt) minus log det(G_main), Haar probability on both S2',explicit_integral_checks=checks,maximum_angular_spin_per_sphere=n,ten_threeform_types=z,unordered_spectrum_count=9,matched_upper_sha256=sha256((ROOT/'rank-three-angular-rule.json').read_bytes()).hexdigest())
    if save:(ROOT/'complementary-angular-kernel.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print('independent exact integrals',checks,'nonzero possible ordered ten-form spins',len(z),'eigenvalues',sorted(set(Q(v['multiplier']) for v in z)))
if __name__=='__main__':run('--save' in sys.argv)

