"""Integrate one conditioned loop of any theta word; independent double-Schwinger and sequential rational vacuum periods."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb,factorial,prod
from random import Random
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpz_mpoly_ctx
from A0004_vacuum import half_gamma
from A0013_angular_transfer import odd,rising2,controls
from A0022_grassmann_period import normal

R=fmpz_mpoly_ctx.get(('x','y','z'));x,y,z=R.gens()
def partitions(e):return product(*(range(n+1) for n in e))
def vectoradd(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def choose(a,b):return prod(comb(i,j) for i,j in zip(a,b))
def reduced_pair(k,h):return prod(k-2*i for i in range(1,h+1))
def outer(k,qt,qx,qy,ex,ey):
    # q_N=R(cos,sin), e=(-sin,cos); the remaining q directions have an ordinary D=11 sphere radial law.
    if qt%2 or (qx+ey)%2 or (qy+ex)%2 or (qx+qy)%2:return Q()
    rad=Q(odd(qt-1)*rising2(k,(qx+qy)//2),rising2(11,(qt+qx+qy)//2))
    ang=Q((-1)**ex*odd(qx+ey-1)*odd(qy+ex-1),rising2(2,(qx+qy+ex+ey)//2))
    return rad*ang
@cache
def short_scalar(b,c,p,j):
    # This is the centred p-pair, j-mean coefficient over pi^(3/2), divided by (q^2)^(11/2+p-b-c).
    power=11+2*p-b-c+j
    if power<=0:return Q()
    return ((-1)**j*half_gamma(b+c-6-p)*half_gamma(5+p-b+j)*half_gamma(5+p-c)
            / (2**p*factorial(b-1)*factorial(c-1)*factorial(power-1)))
def after_short(k,a,b,c,q,l):
    total=Q()
    for mean in partitions(l):
        rem=sub(l,mean);j=sum(mean);p=sum(rem)//2
        if sum(rem)%2 or rem[0]%2:continue
        cf=short_scalar(b,c,p,j)*choose(l,mean)*odd(rem[0]-1)
        q0=vectoradd(q,mean)
        for ex in range(rem[1]%2,rem[1]+1,2):
            for ey in range(rem[2]%2,rem[2]+1,2):
                if (ex+ey)%2:continue
                h=(ex+ey)//2;s=reduced_pair(k,h)*comb(rem[1],ex)*comb(rem[2],ey)*odd(rem[1]-ex-1)*odd(rem[2]-ey-1)
                total+=cf*s*outer(k,*q0,ex,ey)
    return total/(2*half_gamma(5))
def full_gaussian(k,q,l):
    # Covariance cofactors A=y+z, B=x+z, C=-z. Exchange the two columns to obtain a polynomial directly.
    if sum(q)<sum(l):
        return full_gaussian(k,l,q).compose(y,x,z)
    A=y+z;B=x+z;C=-z;det=A*B-C*C
    terms={}
    for ys in partitions(l):
        ny=sum(ys)
        if ny%2:continue
        xs=vectoradd(q,sub(l,ys))
        if xs[0]%2 or ys[0]%2:continue
        g=normal(k,xs[1],xs[2],ys[1],ys[2])*odd(xs[0]-1)*odd(ys[0]-1)*choose(l,ys)
        terms[ny]=terms.get(ny,Q())+g
    scale=1
    from math import lcm
    for v in terms.values():scale=lcm(scale,v.denominator)
    f=sum((int(v*scale)*C**(sum(l)-n)*det**(n//2) for n,v in terms.items()),R.constant(0))
    return Scaled(A**((sum(q)-sum(l))//2)*f,scale)
class Scaled:
    def __init__(self,p,s):self.poly=p;self.den=s
    def compose(self,*args):
        # python-flint's polynomials are callable on polynomials of the same context via compose.
        out=R.constant(0)
        for powers,v in self.poly.terms():out+=int(v)*prod(a**int(n) for a,n in zip(args,powers))
        return Scaled(out,self.den)
def simultaneous(k,a,b,c,q,l):
    F=full_gaussian(k,q,l);h=(sum(q)+sum(l))//2
    assert a+b+c==11+h
    out=Q()
    for t,v in F.poly.terms():
        ix=[m+int(j) for m,j in zip((a,b,c),t)]
        assert sum(ix)==11+2*h
        out+=int(v)*prod(half_gamma(5+h-m) for m in ix)
    return out/(F.den*2**h*2*half_gamma(5+h)*prod(factorial(m-1) for m in (a,b,c)))
def main():
    controls();start=perf_counter();rng=Random(22830);rows=[];nzero=0
    tests=[((0,0,0),(0,0,0)),((0,2,0),(0,0,0)),((0,1,0),(0,1,0)),((0,2,0),(0,0,2)),
           ((0,1,1),(0,1,1)),((2,2,0),(2,0,2)),((1,1,0),(1,1,0)),((0,4,0),(0,2,2)),((0,0,0),(0,6,4))]
    for _ in range(28):
        arr=[[0,0,0] for i in range(2)]
        for j in range(rng.randrange(1,7)):
            k=rng.randrange(3)
            arr[rng.randrange(2)][k]+=1;arr[rng.randrange(2)][k]+=1
        tests.append(tuple(map(tuple,arr)))
    for k in (4,5,6,7,8):
        for i,(q,l) in enumerate(tests):
            h=(sum(q)+sum(l))//2;A=11+h
            for a,b in ((3,4),(min(8,A-2),1+(i%2))):
                c=A-a-b;assert min(a,b,c)>0
                u=simultaneous(k,a,b,c,q,l);v=after_short(k,a,b,c,q,l);w=after_short(k,b,a,c,l,q)
                assert u==v==w,(k,a,b,c,q,l,u,v,w)
                rows.append([k,[a,b,c],q,l,str(u)]);nzero+=bool(u)
    print(json.dumps(dict(comparisons=len(rows),nonzero=nzero,periods=rows,anisotropic_coefficients={k:[reduced_pair(k,h) for h in range(7)] for k in range(4,9)},
        scalar_one_short_bubble_over_pi_three_halves=str(short_scalar(1,1,0,0)),seconds=perf_counter()-start,
        units='Each unshifted example has overall log degree zero and is given in pi/epsilon units. The two answers integrate opposite short loops after the fixed-plane transfer; the reference integrates the full two-column Gaussian and exact projective cofactor polynomial.'),indent=2))
if __name__=='__main__':main()
