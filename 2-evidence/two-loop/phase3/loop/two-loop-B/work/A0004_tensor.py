"""Two-loop homogeneous tensor residues, normalized by pi/eps as in A0004_vacuum."""
from functools import cache
from math import comb, factorial as fact
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import json
from A0004_vacuum import half_gamma, scalar

@cache
def radial(dim,a,b,c):
    assert a+b+c==dim and dim%2
    n=(dim-1)//2
    if min(a,b,c)<1:
        return F(0)
    return (half_gamma(n-a)*half_gamma(n-b)*half_gamma(n-c) /
            (2*half_gamma(n)*fact(a-1)*fact(b-1)*fact(c-1)))

@cache
def rising(a,h):
    return fact(a+h-1)//fact(a-1)

@cache
def moments(a,b,c,m,n):
    """Dict keyed by powers of u^2, u.v, v^2 for (u.k)^m(v.l)^n."""
    r=(m+n)//2
    assert m+n==2*r and a+b+c==11+r
    out={}
    if min(a,b,c)<1:
        # A cancelled leg leaves two independent loop momenta after rerouting.
        return out
    for j in range(min(m,n)+1):
        if (m-j)%2:
            continue
        i,h=(m-j)//2,(n-j)//2
        x=F(0)
        for s in range(i+1):
            for t in range(h+1):
                pa,pb,pc=t,s,r-s-t
                x+=comb(i,s)*comb(h,t)*rising(a,pa)*rising(b,pb)*rising(c,pc)*radial(
                    11+2*r,a+pa,b+pb,c+pc)
        x*=F(fact(m)*fact(n)*2**j,4**r*fact(i)*fact(j)*fact(h))
        if x:
            out[i,j,h]=x
    return out

def clean(v):
    return {k:x for k,x in v.items() if x}

def add(out, key, val):
    if val:
        assert min(key)>=0
        out[key]+=val

def trace(poly, cross):
    out=defaultdict(F)
    for (i,j,h),x in poly.items():
        if cross:
            add(out,(i-1,j+1,h-1),4*i*h*x)
            add(out,(i,j-1,h),j*(11+2*i+2*h+j-1)*x)
        else:
            add(out,(i-1,j,h),2*i*(11+2*i-2+2*j)*x)
            add(out,(i,j-2,h+1),j*(j-1)*x)
    return clean(out)

def rhs(terms,m,n):
    out=defaultdict(F)
    for x,a,b,c in terms:
        for key,k in moments(a,b,c,m,n).items():
            out[key]+=x*k
    return clean(out)

def audit(a,b,c,m,n):
    p=moments(a,b,c,m,n)
    assert p=={(h,j,i):z for (i,j,h),z in moments(b,a,c,n,m).items()}
    if m>=2:
        assert trace(p,False)==rhs([(m*(m-1),a-1,b,c)],m-2,n)
    if m and n:
        z=F(m*n,2)
        assert trace(p,True)==rhs([(z,a-1,b,c),(z,a,b-1,c),(-z,a,b,c-1)],m-1,n-1)

def max_terms(rank):
    return max(sum(((m-j)//2+1)*((rank-m-j)//2+1)
                   for j in range(min(m,rank-m)+1) if (m-j)%2==0)
               for m in range(rank+1))

def main():
    counts={}
    for r in range(5):
        count=0
        for a in range(1,10+r):
            for b in range(1,11+r-a):
                c=11+r-a-b
                for m in range(2*r+1):
                    audit(a,b,c,m,2*r-m)
                    count+=1
                if not r:
                    assert radial(11,a,b,c)==scalar(a,b,c)
        counts[str(2*r)]=count
    for m in range(25):
        audit(8,7,8,m,24-m)
    # Project both pairs in k_mu k_nu l_rho l_sigma into k=h-b, tr k=-2 eps.
    # The first term has (tr k)^2, and the cross terms together have tr k.
    # Choose denominators (5,4,4), log after four numerator powers.
    poly=moments(5,4,4,2,2)
    cross=poly.get((0,2,0),F(0))
    # Independent identity from the scalar moments of k^2 l^2 and (k.l)^2:
    s=scalar(4,3,4)
    v=(scalar(3,4,4)+scalar(5,2,4)+scalar(5,4,2)+2*scalar(4,3,4)
       -2*scalar(4,4,3)-2*scalar(5,3,3))/4
    assert cross==2*(11*v-s)/(11*10*13)
    out=dict(input_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
             scalar_script_sha256=sha256(Path(__file__).with_name('A0004_vacuum.py').read_bytes()).hexdigest(),
             ordered_tests=counts,rank24_tests=25,
             max_terms_per_moment={str(r):max_terms(r) for r in (0,2,4,8,12,20,24,32)},
             rank_four_544={str(k):str(v) for k,v in poly.items()},
             double_complement_544_finite_over_pi=str(-2*cross))
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
