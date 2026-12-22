"""Independent strict Schwinger and coordinate-sphere residues for three open kernels."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial as fac, prod
from pathlib import Path
from hashlib import sha256
import json

W = Path(__file__).resolve().parent
D = 11

@cache
def half(n):
    """Gamma(n+1/2) / sqrt(pi), including negative integer n."""
    if n == 0:
        return Q(1)
    if n > 0:
        return half(n-1)*Q(2*n-1,2)
    return half(n+1)/Q(2*n+1,2)

def counts(ell, m):
    # m[i] pairs the two colors different from i.
    M = sum(m)
    return tuple(ell[i] - M + m[i] for i in range(3))

def sphere(a, ell):
    """Separate coefficient for each invariant on three null polarization vectors."""
    t = 2*D + sum(ell) - 2*sum(a)
    if t < 0:
        return {}
    answer = {}
    N = (sum(ell)+t)//2
    wave = Q((-1)**((sum(ell)-t)//2)) * Q(2)**(t-1) / half((D-1)//2)
    wave *= prod(half((D-1)//2 + l - x)/fac(x-1) for x,l in zip(a,ell))
    wave /= prod(D+2*j for j in range(N))
    for m in product(*(range(1+min(ell[(i+1)%3],ell[(i+2)%3])) for i in range(3))):
        s = counts(ell, m)
        if min(s)<0 or sum(s)>t:
            continue
        z = (t-sum(s))//2
        num = prod(fac(k) for k in ell)
        den = 2**z*fac(z)*prod(fac(k) for k in s+m)
        answer[m] = wave * Q(num,den)
    return answer

def schwinger(a, ell):
    # Gaussian from k1+k2+k3=p. Derivatives on different colors give
    # -T_third / (2U), external means (T_other*T_other/U) p.
    t = 2*D+sum(ell)-2*sum(a)
    answer = {}
    def walk(m,i):
        if i<3:
            for k in range(1+min(ell[(i+1)%3],ell[(i+2)%3])):
                walk(m+(k,),i+1)
            return
        M = sum(m)
        s = counts(ell,m)
        if min(s)<0 or sum(s)>t:
            return
        z = (t-sum(s))//2
        if t-sum(s)!=2*z:
            return
        J=sum(s)+M+z
        dim=D+2*J
        shifts=[sum(s)-s[i]+m[i]+z for i in range(3)]
        b=[x+k for x,k in zip(a,shifts)]
        assert sum(b)==dim
        # Strict scalar residue times exact Schwinger rising factorials.
        radial = prod(half((dim-1)//2-x)/fac(x-1) for x in b)/(2*half((dim-1)//2))
        rising = prod(fac(y-1)//fac(x-1) for x,y in zip(a,b))
        mult = Q(prod(fac(l) for l in ell),prod(fac(q) for q in s+m))
        answer[m] = radial*rising*mult*Q((-1)**(M+z),2**M*fac(z))
    walk((),0)
    return answer

def main():
    tested = coeffs = 0
    sample = []
    grid = list(product(range(1,5), repeat=3)) + [(7,3,1),(2,7,2),(1,2,8),(4,4,3)]
    for a in grid:
        for ell in product(range(4),repeat=3):
            if 2*D+sum(ell)-2*sum(a)<0:
                continue
            left=sphere(a,ell)
            right=schwinger(a,ell)
            assert left==right, (a,ell,left,right)
            tested+=1
            coeffs+=len(left)
            if (a,ell) in [((1,1,1),(1,1,0)),((3,2,3),(2,1,2)),((7,3,1),(2,2,2))]:
                sample.append(dict(a=a,ell=ell,coefficients={str(k):str(v) for k,v in left.items()}))
    out=dict(dimension=D, normalization='pi/epsilon; d^d k d^d l / pi^d',
        tuples=tested, independent_tensor_coefficients=coeffs, samples=sample,
        inputs={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()})
    dest=W/'B10-angular-residue.json'
    dest.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(tested,coeffs,sha256(dest.read_bytes()).hexdigest(),sample[0])
if __name__=='__main__':
    main()
