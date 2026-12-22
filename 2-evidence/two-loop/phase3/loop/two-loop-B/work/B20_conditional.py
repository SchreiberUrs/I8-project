"""Conditional one-loop plane at a proper two-loop face and its exact two-vector moment tests."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb,factorial,prod
from B20_projectors import record


@cache
def rising(x,n):
    return prod((x+i for i in range(n)),start=Q(1))


def multiply(a,b):
    out=defaultdict(Q)
    for u,c in a.items():
        for v,d in b.items():
            key=tuple(x+y for x,y in zip(u,v))
            out[key]+=c*d
    return {k:v for k,v in out.items() if v}


def powers(p,n):
    z=[{(0,)*len(next(iter(p))):Q(1)}]
    for _ in range(n):
        z.append(multiply(z[-1],p))
    return z


def simultaneous(a,b,c,nu,limit):
    # Generating function in J11,J22,2J12.
    det=a*c-b*b
    v={(1,0,0):2*a,(0,1,0):2*c,(0,0,1):2*b,
       (1,1,0):-4*det,(0,0,2):det}
    answer=defaultdict(Q);stage={(0,0,0):Q(1)}
    for h in range(limit+1):
        w=rising(nu/2,h)/factorial(h)
        for m,num in stage.items():
            answer[m]+=prod(factorial(x) for x in m)*num*w
        stage={i:n for i,n in multiply(stage,v).items() if sum(i)<=limit}
    return answer


def triangular(a,b,c,nu,limit):
    d=a-b*b/c;shift=b/c
    # Variables are R=outer radius, A=inner Gaussian along outer direction,
    # Z=inner squared norm in its orthogonal complement.
    u={(2,0,0):shift**2,(1,1,0):2*shift,(0,2,0):1,(0,0,1):1}
    v={(2,0,0):1}
    w={(2,0,0):shift,(1,1,0):1}
    up,vp,wp=[powers(p,limit) for p in (u,v,w)]
    def average(e):
        r,s,h=e
        if s%2:return 0
        assert r%2==0
        return ((2*c)**(r//2)*rising(nu/2,r//2)*(2*d)**(s//2)*rising(Q(1,2),s//2)
                *(2*d)**h*rising((nu-1)/2,h))
    values={}
    for i,j,k in product(range(limit+1),repeat=3):
        if i+j+k>limit:continue
        p=multiply(multiply(up[i],vp[j]),wp[k])
        values[i,j,k]=sum(q*average(e) for e,q in p.items())
    return values


def cartesian(nu,c,d,shift,limit):
    # In W=R^2 rotate both vectors by one uniform angle. Keep all four open
    # coordinate variables before averaging. Variables are cos,sin,R,A,B.
    legs=[{(1,0,1,0,0):shift,(1,0,0,1,0):1,(0,1,0,0,1):-1},
          {(0,1,1,0,0):shift,(0,1,0,1,0):1,(1,0,0,0,1):1},
          {(1,0,1,0,0):1},{(0,1,1,0,0):1}]
    bank=[powers(z,limit) for z in legs]
    @cache
    def means(e):
        i,j,r,s,t=e
        if i%2 or j%2 or s%2 or t%2:return 0,0
        if r%2:return 0,0 # surviving global rotation and inner signs already exclude these
        g=rising(Q(1,2),i//2)*rising(Q(1,2),j//2)/factorial((i+j)//2)
        x=s//2;y=t//2
        outer=(2*c)**(r//2)*rising(nu/2,r//2)
        # Direct product radii and relative angle with density |sin(theta)|^(-2eps).
        whole=(2*d)**(x+y)*rising(nu/2,x+y)
        relative=rising(Q(1,2),x)*rising((nu-1)/2,y)/rising(nu/2,x+y)
        # Conditional true longitudinal Gaussian and one-dimensional transverse radial rule.
        one=(2*d)**x*rising(Q(1,2),x)*(2*d)**y*rising((nu-1)/2,y)
        return g*outer*whole*relative,g*outer*one
    checked=nonzero=0;witness=[]
    for m in product(range(limit+1),repeat=4):
        if sum(m)>limit:continue
        p={(0,)*5:Q(1)}
        for i,j in enumerate(m):p=multiply(p,bank[i][j])
        first=sum(v*means(e)[0] for e,v in p.items());second=sum(v*means(e)[1] for e,v in p.items())
        assert first==second
        checked+=1;nonzero+=bool(first)
        if m in ((2,0,0,2),(2,0,2,0),(1,1,1,1)):witness.append([list(m),str(first)])
    return checked,nonzero,witness


def run():
    data=[]
    tests=[(2,0,3,'2'),(2,1,3,'7/4'),(4,-2,3,'5/3'),(4,1,2,'13/3')]
    for a,b,c,s in tests:
        a,b,c,nu=map(Q,(a,b,c,s))
        p=simultaneous(a,b,c,nu,8)
        q=triangular(a,b,c,nu,8)
        assert len(q)==165 and all(p[m]==v for m,v in q.items())
        data.append([str(nu),[str(a),str(b),str(c)],len(q)])
    opened=[]
    for n in ('2','7/4','5/3'):
        v=cartesian(Q(n),Q(3),Q(5,3),Q(-2,3),8)
        opened.append([n,*v])
    return dict(invariant_moments=data,open_W2_tensor_tests=opened,
       conditional_plane='For fixed outer l with h*l nonzero, perform the inner integral in H plus span(h*l), with N-1 normals, then the outer in H with N normals.',
       normalization='c2(N)=c1(N)c1(N-1) with c1(N)=Gamma(N/2)/Gamma(N/2-epsilon) in the normalized pi measure.',
       determinant='det Gram(h*k,h*l)=|h*l|^2 |P_(W orthogonal to h*l) k|^2',
       scope='The identity begins on positive Euclidean covariance or convergent integrands and continues meromorphically. It fixes the normal assignment at a proper face; no fixed-plane one-loop factorization for arbitrary hard subgraph momentum is assumed.')


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');arg=ap.parse_args()
    result=run();record('B20-conditional',result,arg.verify);print(result['invariant_moments'],[(x[0],x[1],x[2]) for x in result['open_W2_tensor_tests']])
