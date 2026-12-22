"""Single-parameter exact heat-metric formula for the transverse singlet normal-Wick score."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import comb,factorial
from pathlib import Path
import json
from B10_normal_trace import W

@cache
def coeff(alpha,a,b):
    r=a+b;v=Q((-1)**b,factorial(a)*factorial(b))
    for j in range(r):v*=alpha+j
    return v
def diff(alpha,a,b):
    if not (a or b):return Q()
    return coeff(alpha,a,b)*sum(Q(1,alpha+j) for j in range(a+b))

def legendre(n):
    return [Q((-1)**(n-k)*comb(n,k)*comb(n+k,k)) for k in range(n+1)]

def rem(a,P):
    v=list(a)
    while len(v)>=len(P):
        k=len(v)-len(P);w=v[-1]/P[-1]
        if w:
            for i,t in enumerate(P):v[k+i]-=w*t
        v.pop()
    return v+[Q()]*(len(P)-1-len(v))

def mean(P,a):
    return sum(v/Q(i+1) for i,v in enumerate(rem(a,P)))

def column(c,a,b,n):
    h=a+2*b;x=[Q()]*(h+1);dv=x.copy()
    base=coeff(Q(c,2),a,b)
    for i in range(a+1):
        for j in range(b+1):
            u=coeff(Q(1),i,j);d=i+2*j
            for k in range(a-i+1):
                for l in range(b-j+1):
                    z=u*coeff(Q(1,2),k,l)*coeff(Q(c-3,2),a-i-k,b-j-l)
                    x[d]+=z;dv[d]+=(k+2*l)*z
    assert sum(x)==base
    # g(t)=(F(t)-F(1))/(t-1)=sum x_i*(1+t+...+t^(i-1)).
    q=[2*sum(x[i+1:])-2*w for i,w in enumerate(dv)]
    wanted=diff(Q(c,2),a,b)
    assert q[-1]==0
    exact=sum(v/Q(i+1) for i,v in enumerate(q))
    ring=mean(legendre(n),q)
    assert ring==exact==wanted
    return str(ring)

def nested(c,r,a,b):
    # Independent Wishart sum of c-2*epsilon varied directions and r ordinary directions.
    alpha=Q(c,2);beta=Q(r,2)
    z=sum(diff(alpha,i,j)*coeff(beta,a-i,b-j) for i in range(a+1) for j in range(b+1))
    y=sum(coeff(alpha,i,j)*coeff(beta,a-i,b-j) for i in range(a+1) for j in range(b+1))
    assert y==coeff(alpha+beta,a,b) and z==diff(alpha+beta,a,b)

def main():
    cs=range(3,12);tab={};mixed=0;nest=0;positive=0
    for h in (1,2,3,4,5,6,7,8,9,10,11,12,13):
        n=(h+1)//2;P=legendre(n)
        assert all(mean(P,[Q()]*j+[Q(1)])==Q(1,j+1) for j in range(2*n))
        tab[h]=dict(ordinary_algebra_degree=n,dual_scalar_variable='v at 1',polynomial=list(map(str,P)),
         coefficient_to_integral=[str(Q(1,i+1)) for i in range(n)],ordinary_central_response=True)
    sample={}
    for c in cs:
        for a in range(14):
            for b in range((13-a)//2+1):
                d=a+2*b
                v=column(c,a,b,max(1,(d+1)//2));mixed+=1
                if c==3 and d==12:sample[str((a,b))]=v
                if Q(v):positive+=1
                for r in range(1,c-1):
                    nested(c-r,r,a,b);nest+=1
    dst=W/'B10-nested-quadrature.json';src=(Path(__file__),W/'B10-metric-samples.json',W/'B10-upper-spin-exact.json',W/'B10-quartic-ward.json')
    dst.write_text(json.dumps(dict(mixed_metric_exact_columns=mixed,nonzero_columns=positive,exact_nested_convolutions=nest,
          degrees=tab,three_normal_weight_12=sample,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(mixed,positive,nest,tab[12],sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

