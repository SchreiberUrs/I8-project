"""Normalized exceptional-face residues from strict 11D nonminimal tensors.

No spacetime integral is evaluated. The angular space is Gr(2,5), with total
invariant volume one. Circle residues use dt/(2*pi*i). Bivector components
are indexed by ordered pairs i<j, and the L tensors use dB without a 1/2.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, prod
import json
from A0016_residues import plucker


def rising(k, n):
    return prod(range(k,k+n))


def determinant_word(pairs):
    """Polynomial in two independent five-component complex Gaussian columns."""
    terms = {(0,)*10: 1}
    for i,j in pairs:
        nxt = defaultdict(int)
        for powers, coefficient in terms.items():
            for a,b,sign in ((i,j,1),(j,i,-1)):
                expanded = list(powers)
                expanded[a] += 1
                expanded[5+b] += 1
                nxt[tuple(expanded)] += sign*coefficient
        terms = {m:c for m,c in nxt.items() if c}
    return terms


def gaussian_moment(first, second):
    assert len(first) == len(second)
    n = len(first)
    hol, anti = determinant_word(first), determinant_word(second)
    result = 0
    for m,c in hol.items():
        if m in anti:
            result += c * anti[m] * prod(factorial(j) for j in m)
    # Gram-Schmidt gives independent squared norms Gamma(5,1) and Gamma(4,1)
    # and an independent invariant oriented two-plane.
    return Q(result, rising(5,n)*rising(4,n))


def two_variable_integral(n):
    # Squared singular values of the upper 2x2 block of a unitary 2-frame.
    # Normalize the density (x-y)^2 (1-x)(1-y) on [0,1]^2.
    def beta(j):
        return Q(1,(j+1)*(j+2))
    return 72*(beta(n+2)*beta(n)-beta(n+1)**2)


def primary_controls():
    pivot = (0,1)
    rows = []
    for n in range(17):
        g = gaussian_moment([pivot]*n,[pivot]*n)
        assert g == two_variable_integral(n) == Q(1,plucker(n))
        rows.append(str(g))
    for i,j in combinations(range(5),2):
        for k,l in combinations(range(5),2):
            assert gaussian_moment([(i,j)],[(k,l)]) == Q(int((i,j)==(k,l)),10)
    words = [[(0,1),(2,3)],[(0,2),(1,3)],[(0,3),(1,2)]]
    gram = [[gaussian_moment(a,b) for b in words] for a in words]
    assert all(a-b+c == 0 for a,b,c in gram)
    assert gram[0][0]*gram[1][1]-gram[0][1]*gram[1][0] > 0
    return dict(highest_weight_moments_for_k_0_through_16=rows,
                independent_Selberg_integrals=17, degree_one_matrix_comparisons=100,
                degree_two_Plucker_Gram=[[str(x) for x in row] for row in gram])


def determinant(rows):
    matrix = [list(map(Q,row)) for row in rows]
    value = Q(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j,len(rows)) if matrix[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            matrix[j],matrix[pivot] = matrix[pivot],matrix[j]
            value = -value
        scale = matrix[j][j]
        value *= scale
        for i in range(j+1,len(rows)):
            factor = matrix[i][j]/scale
            for k in range(j+1,len(rows)):
                matrix[i][k] -= factor*matrix[j][k]
    return value


def full_bivector(t,z):
    v = [1,0]+[-a for a in z[3:]]
    w = [0,1]+list(z[:3])
    pairs = list(combinations(range(5),2))
    U = {key:v[key[0]]*w[key[1]]-v[key[1]]*w[key[0]] for key in pairs}
    h = sum(x*x for x in U.values())
    assert h == sum(x*x for x in v)*sum(x*x for x in w)-sum(a*b for a,b in zip(v,w))**2
    return {key:t*a for key,a in U.items()},h


def chart_test(t,z,lengths):
    coordinates = [(0,k) for k in range(2,5)]+[(1,k) for k in range(2,5)]
    base,h = full_bivector(t,z)
    radial = full_bivector(t+1,z)[0]
    derivatives = [{k:radial[k]-v for k,v in base.items()}]
    for j in range(6):
        shifted = list(z)
        shifted[j] += 1
        change = full_bivector(t,shifted)[0]
        derivatives.append({k:change[k]-v for k,v in base.items()})
    total = 1
    pos = 0
    for length in lengths:
        components = [(0,1)]+coordinates[pos:pos+length]
        angular = derivatives[pos+1:pos+length+1]
        def alternate(vectors):
            return determinant([[base[k]]+[d[k] for d in vectors] for k in components])
        component = alternate(angular)
        assert component == t**(length+1)
        for j in range(length):
            assert alternate(angular[:j]+[derivatives[0]]+angular[j+1:]) == 0
        total *= component
        pos += length
    q = sum(k+1 for k in lengths)
    eta = sum(v*v for v in base.values())
    assert Q(base[0,1]**(q-5)*total, eta**q) * t**5 == Q(1,h**q)


def fiber_jet():
    # More generally, alternate 1+k factors B,dB... in disjoint coordinate
    # blocks of lengths k. Each block contributes tbar^(k+1) times its
    # angular form and has denominator eta^(k+1). Multiply by B0^(q-5).
    rows = []
    for lengths in ((1,1,1,1,1,1), (2,2,2), (3,3), (6,)):
        for t,z in ((2,[1,2,0,-1,2,3]),(-3,[0,-4,1,5,2,2]),(7,[4,0,-3,2,1,6])):
            chart_test(t,z,lengths)
        assert sum(lengths) == 6
        q = sum(k+1 for k in lengths)
        p = q-5
        assert p-q == -5
        # A block L^(k) has ghost -2-k, since Bbar has -2 and dBbar -1.
        raw_ghost = 2*p+sum(-2-k for k in lengths)
        assert raw_ghost == -4
        assert raw_ghost+10 == 6
        value = gaussian_moment([(0,1)]*p,[(0,1)]*p)
        assert value == Q(1,plucker(p))
        rows.append(dict(block_r_orders=lengths, eta_denominator_power=q,
                         holomorphic_bivector_power=p, meromorphic_normal_order=5,
                         residue=str(value), r_degree=6, pure_ghost_before_chart_factor=raw_ghost,
                         chart_spinor_factor_degree=10))
    return rows


if __name__ == "__main__":
    print(json.dumps(dict(angular_checks=primary_controls(), uncontracted_face_probes=fiber_jet(),
        meaning="Polarized normal-slice test tensors in normalized geometric units. No CJS Ward insertion was measured."),
        indent=2))

