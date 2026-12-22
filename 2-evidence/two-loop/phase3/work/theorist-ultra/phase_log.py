"""Independent position-space normal-splitting logarithm for the D=11 two-loop boxes."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
D=11


@lru_cache(maxsize=None)
def gamma_half(n):
    # Gamma(n+1/2)/sqrt(pi), for all integer n.
    if n==0:
        return F(1)
    if n>0:
        return (n-F(1,2))*gamma_half(n-1)
    return gamma_half(n+1)/(n+F(1,2))


def rising(x,r):
    return prod(x+j for j in range(r))


def dot2(A,B,channels):
    s,t,u=channels
    gram=((0,s,u,t),(s,0,t,u),(u,t,0,s),(t,u,s,0))
    return sum(gram[i][j] for i in A for j in B)


def mul(a,b):
    out=defaultdict(F)
    for k,c in a.items():
        for l,d in b.items():
            out[tuple(x+y for x,y in zip(k,l))]+=c*d
    return {key:val for key,val in out.items() if val}


def log_coeff(paths,channels):
    # The four simplex coordinates other than u0 multiply cumulative path momenta.
    shifts=[tuple(path[:i+1]) for path in paths for i in range(len(path))]
    z=(0,)*len(shifts)
    gram={}
    for i,A in enumerate(shifts):
        for j in range(i,len(shifts)):
            B=shifts[j]
            exp=tuple(int(r==i)+int(r==j) for r in range(len(shifts)))
            val=F(dot2(A,B,channels),2 if i==j else 1)
            if val:
                gram[exp]=val
    powers=[{z:F(1)}]
    for _ in range(4):
        powers.append(mul(powers[-1],gram))
    sizes=[len(path)+1 for path in paths]
    masses=[F(dot2(p,p,channels),2) if len(p)==2 else 0 for p in paths]
    answer=0
    possible=[range(5) if m else range(1) for m in masses]
    for js in product(*possible):
        r=4-sum(js)
        if r<0:
            continue
        scale=-2*prod(gamma_half(5-i-j)/factorial(j) for i,j in zip(sizes,js))/gamma_half(5)
        scale*=prod(m**j for m,j in zip(masses,js))/(factorial(r)*rising(F(11,2),r))
        for exponents,coef in powers[r].items():
            moment=1
            index=0
            for n,j in zip(sizes,js):
                vec=[j,*exponents[index:index+n-1]]
                vec[-1]+=j
                moment*=F(prod(factorial(v) for v in vec),factorial(n-1+sum(vec)))
                index+=n-1
            answer+=scale*coef*moment
    return answer


@lru_cache(maxsize=None)
def two_boxes(channels):
    return sum(log_coeff(paths,channels) for paths in
               (((0,1),(2,3),()),((0,1),(2,),(3,))))


def physical(s,t,u):
    return sum(x[0]**2*two_boxes(x) for x in permutations((s,t,u)))


def main():
    # The scalar residues below use normalized loop measures; the unit pi is factored out.
    vacuum=-2*prod(gamma_half(5-a)/factorial(a-1) for a in (3,4,4))/gamma_half(5)
    assert vacuum==-F(1,5670)
    values=[physical(1,t,-1-t) for t in range(7)]
    a=values[0]/2
    b=(values[1]-66*a)/4
    for t,answer in enumerate(values):
        u=-1-t
        assert answer==a*(1+t**6+u**6)+b*(t*u)**2
    assert (a,b)==(-F(4*438,48*5791500),F(4*53,48*5791500))
    print("vacuum log/pi",vacuum,"four-graviton log/pi",a,b,"seven values",values)
    print("sha256",sha256(Path(__file__).read_bytes()).hexdigest())


if __name__=="__main__":
    main()
