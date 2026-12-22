"""Four positive exchange orbits for the complementary-chart logarithmic kernel on ten three-forms."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,prod,sqrt
from functools import cache
from hashlib import sha256
from pathlib import Path
import json,sys
@cache
def logmom(i):return Q(2,i+1)*sum(Q(1,2*h+1) for h in range(i+1))
def moment(i,j):return (logmom(i)+logmom(j))/(2*(i+j+2))
@cache
def mixed(k,d):return sum(comb(k,h)*moment(h+d,k-h+d) for h in range(k+1))
def prodpoly(P,a):return [(-a*v+(P[i-1] if i else 0)) for i,v in enumerate(P)]+[P[-1]]
def solve(A,b):
    z=[list(map(Q,v))+[Q(x)] for v,x in zip(A,b)];n=len(b)
    for j in range(n):
        a=next(k for k in range(j,n) if z[k][j]);z[a],z[j]=z[j],z[a];h=z[j][j];z[j]=[v/h for v in z[j]]
        for k in range(n):
            if j!=k:
                h=z[k][j];z[k]=[v-h*w for v,w in zip(z[k],z[j])]
    return [r[-1] for r in z]
def poly(p,x):return sum(v*x**j for j,v in enumerate(p))
def positive(a,b,t):
    if b<0:return a>0 and a*a>b*b*t
    if b==0:return a>0
    return a>=0 or b*b*t>a*a
def construct(grid):
    m=[mixed(k,0) for k in range(5)];H=[[m[i+j] for i in range(3)] for j in range(3)];v=[mixed(k,1) for k in range(3)]
    g=solve(H,v);E=mixed(0,2)-sum(a*b for a,b in zip(g,v));assert E>0
    for triple in combinations([Q(i,grid) for i in range(1,2*grid)],3):
        p=[1]
        for x in triple:p=prodpoly(p,x)
        A=sum(t*m[j] for j,t in enumerate(p))
        if A==0:continue
        h=sum(t*m[j+1] for j,t in enumerate(p))/A
        if h in triple or not 0<h<2:continue
        X=sorted((*triple,h));w=solve([[x**k for x in X] for k in range(4)],m[:4])
        if min(w)<=0:continue
        y=[1/(t*prod(x-z for z in X if z!=x)) for x,t in zip(X,w)]
        t=E/sum(a*b*b for a,b in zip(w,y));v0=[poly(g,x) for x in X]
        for sign in (1,-1):
            Y=[d*sign for d in y]
            if not all(positive(v-max(0,x-1),d,t) and positive(x*x/4-v,-d,t) for x,v,d in zip(X,v0,Y)):continue
            for i in range(5):
                for j in range((4-i)//2+1):
                    a=b=Q(0)
                    for x,v,d,q in zip(X,v0,Y,w):
                        if j==0:aa,bb=1,0
                        if j==1:aa,bb=v,d
                        if j==2:aa,bb=v*v+d*d*t,2*v*d
                        a+=q*x**i*aa;b+=q*x**i*bb
                    assert a==mixed(i,j) and not b
            return X,w,v0,Y,t,E
    return None
def run(save):
    for grid in (5,8,12,20,32):
        r=construct(grid)
        if r:break
    assert r
    X,w,V,Y,t,E=r
    rows=[dict(sigma=str(x),weight=str(q),product_rational=str(v),product_sqrt_coefficient=str(d)) for x,q,v,d in zip(X,w,V,Y)]
    vals=[]
    for x,v,y in zip(X,V,Y):
        v=float(v)+float(y)*sqrt(float(t));s=sqrt(float(x*x)-4*v);vals.append([(float(x)+s)/2,(float(x)-s)/2])
    obj=dict(angular_kernel_sha256=sha256((Path(__file__).resolve().parent/'complementary-angular-kernel.json').read_bytes()).hexdigest(),grid=grid,common_radicand=str(t),conditional_residual=str(E),nodes=rows,xy_preview=vals,exact_moments=9,proof='The 4x4 moment Gram matrix of 1,sigma,sigma^2,pi is positive definite. Any point-evaluation cubature for the symmetrized odd-odd angular polynomial needs at least four exchange orbits.')
    if save:(Path(__file__).resolve().parent/'rank-seven-angular-cubature.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')
    print('least orbit count',len(rows),'grid',grid,'x,y',vals,'weights',list(map(str,w)),'common radical',t,flush=True)
if __name__=='__main__':run('--save' in sys.argv)

