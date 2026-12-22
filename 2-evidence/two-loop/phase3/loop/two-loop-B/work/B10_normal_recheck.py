"""Independent two-frame cartesian validation and a nonzero two-vertex coordinate-space control."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from functools import cache
from pathlib import Path
import hashlib
import json

W=Path(__file__).resolve().parent

def harmonic(n):
    return sum((Q(1,j) for j in range(1,n+1)),Q(0))

@cache
def series(k,x,h):
    # (1-t*x)^(-k)
    return [comb(k+j-1,j)*x**j for j in range(h+1)]

def product_at(a,b,n):
    return sum(a[i]*b[n-i] for i in range(n+1))

def cartesian(a,b,h,x,y):
    # Two independent two-dimensional Gaussian vectors in routing eigen-directions.
    # Their radial squares are Exp(1), and the angle is uniform.
    s=Q(comb(2*b,b),4**b)
    out=[Q(0)]*(h+1)
    for i in range(a+1):
        f=s*comb(a,i)*factorial(i+b)*factorial(a-i+b)
        v=series(i+b+1,x,h)
        w=series(a-i+b+1,y,h)
        for n in range(h+1):
            out[n]+=f*product_at(v,w,n)
    return out

def original(h,x,y):
    v=series(1,x,h)
    w=series(1,y,h)
    den=[product_at(v,w,i) for i in range(h+1)]
    return [sum(Q(1,j)*(x**j+y**j)*den[i-j] for j in range(1,i+1)) for i in range(h+1)]

def half(n):
    # Gamma(n+1/2) divided by sqrt(pi), for n>=0.
    return Q(factorial(2*n),4**n*factorial(n))

def external_sunset(d,a,b,c):
    n=d-a-b-c
    vals=[half((d-1)//2-i) for i in (a,b,c)]
    return (-1)**n*prod(vals)/(2*factorial(n)*half((3*d-1)//2-a-b-c)*
                             prod(factorial(i-1) for i in (a,b,c)))

def benchmark():
    schwinger=-Q(1,2)*external_sunset(13,1,1,2)
    # Fourier transform in eleven dimensions, differentiated on the two internal scalar factors:
    # Res Gamma(1-d) at d=11-2 eps has positive residue 1/(2*10!).
    d=11
    fourier=Q(1,2)*(Q(d,2)-1)**2*(d-1)*half(4)**3/(2*factorial(10)*half(15))
    assert fourier==schwinger and fourier>0
    return dict(coefficient_over_pi=str(fourier),two_paths='k,l against a transverse traceless tester',
                coefficient_units='(p^2)^10 times the compact normal trace of the tester')

def main():
    p=W/'B10-normal-trace.json'
    rows=json.loads(p.read_bytes())['coefficients']
    checks=0
    for n,rs in rows.items():
        h=int(n)
        for x,y in ((1,0),(2,-3),(3,3),(-2,5)):
            data=[Q(0)]*(h+1)
            for a,b,c in rs:
                v=cartesian(a,b,h,x,y)
                data=[u+Q(c)*z for u,z in zip(data,v)]
            assert data==original(h,x,y)
            checks+=h+1
    b=benchmark()
    path=W/'B10-normal-recheck.json'
    path.write_text(json.dumps(dict(cartesian_coefficients=checks,benchmark=b,
        inputs={q.name:hashlib.sha256(q.read_bytes()).hexdigest() for q in (p,Path(__file__))}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(checks,b,hashlib.sha256(path.read_bytes()).hexdigest())

if __name__=='__main__':
    main()
