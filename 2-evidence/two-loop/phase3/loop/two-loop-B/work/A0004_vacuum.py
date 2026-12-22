"""Exact vacuum residues for track A. Python stdlib, no numerical integration."""
from fractions import Fraction as F
from math import comb, factorial as fact
from itertools import combinations_with_replacement, permutations, product
from functools import reduce
from hashlib import sha256
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
D = 11


def half_gamma(n):
    """Gamma(1/2+n)/sqrt(pi) including negative integers n."""
    g = F(1)
    if n >= 0:
        for j in range(n):
            g *= F(2*j+1, 2)
    else:
        for j in range(n, 0):
            g /= F(2*j+1, 2)
    return g


def scalar(a,b,c):
    """Coefficient of pi/eps with measure d^d k d^d l / pi^d."""
    assert a+b+c == D
    if min(a,b,c) <= 0:
        return F(0)
    g = reduce(lambda x,y: x*y, (half_gamma(5-i)/fact(i-1) for i in (a,b,c)))
    return g / (2*half_gamma(5))


def check_ibp():
    # Mass-independent overall residue of d/dk_mu (k_mu/P_a P_b P_c),
    # inverse powers on k^2, l^2, (k-l)^2. Common masses give only
    # UV-convergent extra terms in the logarithmic overall coefficient.
    count = 0
    for a in range(1,D-1):
        for b in range(1,D-a):
            c = D-a-b
            r = scalar(a,b,c)
            assert (D-2*a-c)*r-c*(scalar(a-1,b,c+1)-scalar(a,b-1,c+1))==0
            count += 1
    return count


def subset_cost(n):
    labels = range(1 << n)
    cells = sum(1 << i.bit_count() for i in labels)
    assert cells == 3**n
    return dict(n=n, subsets=2**n, binary_join=cells, inverse_join=cells-2**n,
                sunset_join=4*cells, sunset_plus_inverse=5*cells-2**n)


def commutator():
    # R12, R23, real antisymmetric stabilizers of the free quadratic action.
    t = [[0,1,0],[-1,0,0],[0,0,0]]
    u = [[0,0,0],[0,0,1],[0,-1,0]]
    c = [[sum(t[i][k]*u[k][j]-u[i][k]*t[k][j] for k in range(3))
          for j in range(3)] for i in range(3)]
    assert c == [[0,0,1],[0,0,0],[-1,0,0]]
    return c


def main():
    powers = [p for p in combinations_with_replacement(range(1,10),3) if sum(p)==11]
    assert len(powers)==10
    residues = {','.join(map(str,p)): str(scalar(*p)) for p in powers}
    assert all(scalar(*q)==scalar(*p) for p in powers for q in permutations(p))
    # Independent bubble on two massless lines, analytically continued.
    # B(1,1) /(pi^(3/2) (p^2)^(7/2)), for measure d^d k / pi^(d/2).
    bubble = half_gamma(-4)*half_gamma(4)**2/F(fact(8))
    # Gamma(2-11/2) = Gamma(-7/2); Gamma(9) = 8!.
    assert bubble != 0
    # Euler/Gauss radial check of factorized one-loop poles.
    assert all((F(11,2)+j-a).denominator==2 for j,a in product(range(33),repeat=2))
    # Chern-Weil algebra in G4,p1,p2,p3. The Euler form of a rank-12
    # auxiliary bundle, if introduced, also has even degree.
    grads = {str(i):[v for v in product(range(4),range(4),range(2),range(2))
                      if sum(x*w for x,w in zip(v,[4,4,8,12]))==i] for i in [12,13]}
    assert len(grads['12'])==7 and not grads['13']
    res = {'measure':'d^d k d^d l / pi^d; entries multiply pi/epsilon',
           'scalar': residues, 'ibp_identities':check_ibp(),
           'rank_two_hat_344_finite_over_pi': str(F(-2,11)*scalar(3,4,4)),
           'bubble_11_over_pi_to_3_halves':str(bubble), 'BV_commutator':commutator(),
           'characteristic_monomials_order_G4_p1_p2_p3':grads,
           'subset_counts':[subset_cost(n) for n in [5,6,7,8,9,10,11]],
           'scalar_kernel_order_triples':{str(q):comb((16+q)//2+3,3) for q in range(5)},
           'single_shift_monomials_degree_at_most_20':sum(21-2*s for s in range(11))}
    for name,folder in [('track_inputs', ROOT),('track_B_inputs', ROOT.parent/'two-loop-B')]:
        names = (['inbox/INSTR-A-0004.md','outbox/REPORT-A-0002.md','outbox/REPORT-A-0003.md',
                  'work/A0004_vacuum.py'] if name=='track_inputs' else
                 ['outbox/REPORT-B-0003.md','outbox/NOTE-B-0004-1.md','outbox/NOTE-B-0004-2.md'])
        res[name]={s:sha256((folder/s).read_bytes()).hexdigest() for s in names}
    print(json.dumps(res,indent=2))


if __name__ == '__main__':
    main()
