"""Sparse endpoint derivative contractions, signed homogeneous sampling, and rational projective cubature."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement,product
from math import comb,prod

from B8_nine_plane_d9 import fmpz_mat as M
from B18_flags import publish


def jets(d):
    arms=[u for i in range(3) for u in combinations_with_replacement(range(d),i)]
    return arms,[z for z in product(arms,repeat=3) if sum(map(len,z))<=2]


def layouts(d):
    J=lambda k:comb(k*d+2,2)
    return [J(3-j)*J(j+1) for j in range(3)]


def check_derivatives(d):
    arms,js=jets(d)
    ix={a:i for i,a in enumerate(arms)}
    def matrix(seed):
        return M([[((seed*(a+2)*(b+3)+13*a-7*b)%17)-8 for b in range(2)] for a in range(2)])
    def tag(der,field):
        return sum((1+ix[x])*17**i for i,x in enumerate(der))+sum((1+f)*3**i for i,f in enumerate(field))
    fl=list(product(range(2),repeat=3));Z=M(2,2)
    V={(a,s):matrix(7*tag(a,s)) for a in js for s in fl}
    W={(b,t):matrix(11*tag(b,t)+1) for b in js for t in fl}
    @cache
    def g(j,a,b,x,y):return matrix(5+3*j+7*ix[a]+3*ix[b]+11*x+13*y)
    direct=Z
    for a,b,s,t in product(js,js,fl,fl):
        v=V[a,s]
        for j in range(3):v=v*g(j,a[j],b[j],s[j],t[j])
        direct=direct+v*W[b,t]
    data={(a,(),s):v for (a,s),v in V.items()};counts=[]
    for j in range(3):
        nxt={};uses=0
        for (left,right,s),v in data.items():
            for b in arms:
                if sum(map(len,right))+len(b)>2:continue
                for y in (0,1):
                    k=left[1:],right+(b,),s[:j]+(y,)+s[j+1:]
                    nxt[k]=nxt.get(k,Z)+v*g(j,left[0],b,s[j],y);uses+=1
        data=nxt;counts.append(uses//16)
    val=sum((v*W[b,s] for (a,b,s),v in data.items()),Z)
    assert val==direct and not val.is_zero() and counts==layouts(d)
    return dict(space=d,derivative_layouts_per_end=len(js),sequential_block_counts=counts,
                literal_ordered_flavour_terms=len(js)**2*len(fl)**2,result=[int(v) for v in val.entries()])


def projective(F,d):
    # Work on a single affine ray chart w=(y,1). eta^2=w.w, x=w/eta.
    # The weighted average of the even part is obtained by homogenizing to degree F.
    from B19_fibre_sew import sphere
    assert F%2==0
    raw={(a,b):Q(((a+2)*(b+3)*7)%19-9) for a in range(4) for b in range(4-a)}
    def mul(v,w):
        out=defaultdict(Q)
        for (a,b),x in v.items():
            for (c,e),y in w.items():out[a+c,b+e]+=x*y
        return dict(out)
    P={(0,0):Q(1)}
    for i in range(3):P=mul(P,raw)
    assert max(sum(x) for x in P)<=F
    want=sum(x*sphere((),(a,b)) for (a,b),x in P.items())
    # Interpolate on F+1 affine integer rays of a two-plane inside the 11-sphere.
    # The polynomial uses x_1,x_11 only; set other y=0 here for the projective
    # coefficient check. The independent full 11D sphere calculation is below.
    vals=[]
    for y in range(F+1):
        s=Q(1+y*y)
        ev=sum(c*y**a/s**((a+b)//2) for (a,b),c in raw.items() if (a+b)%2==0)
        od=sum(c*y**a/s**((a+b+1)//2) for (a,b),c in raw.items() if (a+b)%2)
        got=(ev**3+3*ev*od**2*s)*s**(F//2)
        direct=sum(c*y**a*s**((F-a-b)//2) for (a,b),c in P.items() if (a+b)%2==0)
        assert got==direct;vals.append(got)
    # Homogenize on the entire 11-dimensional sphere using the entire norm,
    # evaluating the exact functional on the resulting expanded polynomial.
    test=0;dim=11
    @cache
    def rad(x,k):
        if not k:return sphere((),x)
        return sum(rad(x[:j]+(x[j]+2,)+x[j+1:],k-1) for j in range(dim))
    act=sum(c*rad((a,)+(0,)*(dim-2)+(b,),(F-a-b)//2) for (a,b),c in P.items() if (a+b)%2==0)
    assert act==want and want
    return dict(maximum_degree=F,projective_ray_checks=len(vals),rational_sphere_integral=str(want),
                full_affine_simplex_nodes=comb(F+d-1,d-1))


def signed(m,f):
    from B19_fibre_sew import cliff,parity
    import numpy as np
    b=m-f;gam=cliff(f);d=len(gam[0]);N=2*m+1;O=(1<<f)-1
    def q(x,s,j):return (3*j+7*s+3*(s.bit_count()+1)*j+2*x)%13-6
    def eval0(x,mask,i):return q(x,mask,i)
    exact=0
    for parts in product(range(5),repeat=m):
        masks=[0]*5
        for i,j in enumerate(parts):masks[j]|=1<<i
        exact+=parity([j&O for j in masks])*prod(eval0(1,s,j) for j,s in enumerate(masks))
    const=0
    for t in range(1,N+1):
        coef=prod(Q(-j*j,t*t-j*j) for j in range(1,N+1) if j!=t)/t**m
        val=0
        for mask in range(1<<b):
            factors=[]
            for j in range(5):
                v=np.zeros((d,d),dtype=object)
                for s in range(1<<m):
                    v+=gam[s&O]*(eval0(1,s,j)*t**s.bit_count()*(-1)**(mask&(s>>f)).bit_count())
                factors.append(v)
            A=gam[0]
            for v in factors:A=A@v
            val+=int(np.trace(gam[-1].T@A))*(-1)**mask.bit_count()
        const+=coef*val/(2**b*d)
    assert const==exact and exact
    return dict(labels=m,fermions=f,signs=2**b,positive_rational_rays=N,coefficient=str(exact))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=dict(sparse_derivative_jet_tests=[check_derivatives(i) for i in (1,2)],
           eleven_dimensional_block_counts=layouts(11),projective_test=projective(10,11),
           signed_degree_tests=[signed(5,2),signed(5,4)])
    publish('B19-jet-sew.json',z,v.verify);print(z)
