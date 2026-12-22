"""Three spectator directions and simple three-particle cuts of odd-D logarithmic sunsets."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from hashlib import sha256
from itertools import product
import json
import sys

BASE = Path(__file__).resolve().parent

def half(k):
    """Gamma(k+1/2)/sqrt(pi) for integer k of either sign."""
    if k >= 0:
        return Q(factorial(2*k), 4**k*factorial(k))
    return Q((-4)**(-k)*factorial(-k), factorial(-2*k))

def direct(d, powers):
    n = d-sum(powers)
    h = (d-1)//2
    out = Q((-1)**n, 2*factorial(n)*factorial(powers[0]-1)
            *factorial(powers[1]-1)*factorial(powers[2]-1))
    for a in powers:
        out *= half(h-a)
    return out/half(h+n)

def simple_phase_residue(d):
    # 2*pi^2 times the positive energy 3-cone volume divided by pi^d,
    # with the Euclidean (-1)^(d-3) sign. Return units of pi.
    # Two-body area c=2^(2-d)*pi^((d-1)/2)/Gamma((d-1)/2).
    h=(d-1)//2
    z=(d-3)//2
    return (Q(2**1, 2**(2*d-4)*factorial(h-1)**2)
            *half(z)*factorial(d-3)/half(3*z+1))

def laplace_cut(d, powers):
    n = d-3
    coeff = simple_phase_residue(d)
    for a in powers:
        for j in range(1, a):
            # Euclidean q-Laplacian on the simple cut coefficient.
            coeff *= Q(n*(2*n+d-2), j*(2*j+2-d))
            n -= 1
    assert n == d-sum(powers)
    return coeff

def bilinear(t,v,w):
    return t[0]*v[0]*w[0]+t[1]*(v[0]*w[1]+v[1]*w[0])+t[2]*v[1]*w[1]

def main():
    tested=0
    ir_unsafe=0
    for d in range(3,24,2):
        for a in range(1,d-1):
            for b in range(1,d-a):
                for c in range(1,d-a-b+1):
                    p=(a,b,c)
                    assert laplace_cut(d,p)==direct(d,p)
                    tested+=1
                    ir_unsafe += 2*max(p)>=d
    rank_one=0
    for paths in product((1,2,5),repeat=3):
        a,b,c=paths
        # adj(sum T_i v_i v_i^t) = b e1^2 + a e2^2 + c (e1-e2)^2.
        adj=(b+c,-c,a+c)
        for t in product((-2,1,3),repeat=3):
            left=t[0]*adj[0]+2*t[1]*adj[1]+t[2]*adj[2]
            right=sum(weight*bilinear(t,v,v) for weight,v in
                      [(b,(1,0)),(a,(0,1)),(c,(1,-1))])
            assert left==right
            rank_one+=1
    line=laplace_cut(11,(1,1,1))/3
    endpoint=-2*laplace_cut(13,(1,2,1))
    contact=laplace_cut(11,(3,4,4))
    assert line==Q(1,826081027200) and endpoint==Q(1,11978174894400)
    archive=BASE.parent/'two-loop-strategy'/'verify_schwinger_ward.py'
    receipt=dict(triples=tested,soft_power_divergent=ir_unsafe,rank_one_checks=rank_one,
                 line_over_pi=str(line),endpoint_over_pi=str(endpoint),contact_over_pi=str(contact),
                 inputs={f.name:sha256(f.read_bytes()).hexdigest()
                         for f in (Path(__file__),archive,BASE/'evanescent_cut_kernel.py')})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:
        (BASE/'ward-single-cut.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':
    main()
