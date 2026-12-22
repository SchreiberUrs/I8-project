"""Exact control for independent tangent shifts at the first source-count threshold.

The angular exterior coefficient, an ordered Clifford scalar, and the two
corner caps are separate tests; no transfer to the component theory is made.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
import json
from A0016_angular_face import determinant, two_variable_integral
from A0016_geometry import gamma, pairing, rref, unit
from A0016_residues import plucker


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def trans(a):
    return list(map(list, zip(*a)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def multiply(a,b):
    return [[dot(row,col) for col in trans(b)] for row in a]


def plus(a,b):
    return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]


def projective_fields(z):
    # Graph plane S=(1;Z), quotient map P=(-Z,1).  dZ=P (dA) S.
    s=identity(2)+z
    p=[[-a,-b]+row for (a,b),row in zip(z,identity(3))]
    return [[p[i][a]*s[b][j] for a,b in product(range(5),repeat=2)]
            for i,j in product(range(3),range(2))]


def angular():
    fixtures=[([[0,0],[0,0],[0,0]], [[0,0],[0,0],[0,0]]),
              ([[1,2],[-1,0],[3,2]], [[1,2],[-1,0],[3,2]]),
              ([[2,-1],[1,3],[0,2]], [[1,-1],[3,2],[-1,4]]),
              ([[2,1],[0,-3],[1,4]], [[1,2],[-2,0],[1,3]])]
    indices=list(product(range(3),range(2)))
    checks=[]
    for z,w in fixtures:
        # Compact real frames have w=z; the polynomial identity extends to
        # independent holomorphic and antiholomorphic graph coordinates.
        a,b=projective_fields(z),projective_fields(w)
        g=multiply(a,trans(b))
        left=plus(identity(3),multiply(z,trans(w)))
        right=plus(identity(2),multiply(trans(z),w))
        h=determinant(right)
        assert determinant(left)==h and h
        tensor=[[left[i][k]*right[j][l] for k,l in indices] for i,j in indices]
        assert g==tensor and determinant(g)==h**5
        checks.append(dict(h=str(h),inverse_metric_determinant=str(determinant(g))))
    colors=[((1,0),(0,1),(-1,-1)), ((1,0),(0,1),(1,1)),
            ((1,1),(1,1),(1,1))]
    determinants=[int(determinant([[1,*v] for v in c])) for c in colors]
    assert determinants==[3,-1,0]
    out=[]
    for c in determinants:
        # d^6z d^6 zbar h^-5 is the normalized invariant volume, up to
        # one common chart-volume constant. h^-21 is the residual character.
        res=c**6*two_variable_integral(21)
        assert res==Q(c**6,plucker(21))
        out.append(str(res))
    return dict(angular_fixtures=checks,color_determinants=determinants,
                holomorphic_pole_after_twelve_shifts=2*18-12,
                compensated_momentum_spin_tests=12,polynomial_bivector_test_power=19,
                residual_exponent_under_invariant_measure=21,
                normalized_angular_residues=out)


def clifford():
    # At the pivot each compensated grade-two probe selects the tangent
    # lambda generator replacing one of 123 by 4 or 5, modulo scale/sign.
    basis=[unit((7^(1<<j))|(1<<h)) for h in (3,4) for j in range(3)]
    gs=[[[pairing(a,gamma(i,b)) for b in basis] for a in basis] for i in range(11)]
    assert [i for i,g in enumerate(gs) if any(x for row in g for x in row)]==[5,6,7]
    p=(2,3,5)
    g=[[sum(p[h]*gs[5+h][i][j] for h in range(3)) for j in range(6)] for i in range(6)]
    assert g==trans(g) and len(rref(g,6)[1])==4
    assert all(g[i][j]==0 for i,j in product(range(6),repeat=2) if i//3==j//3)
    @cache
    def scalar(order):
        if not order:return 1
        return sum((-1)**(i+1)*g[order[0]][order[i]]*
                   scalar(order[1:i]+order[i+1:]) for i in range(1,len(order)))
    hist=Counter()
    alt=0
    pairs=0
    first=None
    for order in permutations(range(6)):
        v=scalar(order)
        assert scalar(order[1:]+order[:1])==v
        hist[v]+=1
        sign=(-1)**sum(order[i]>order[j] for i in range(6) for j in range(i+1,6))
        alt+=sign*v
        pairs+=v*v
        if first is None and v:first=[list(order),v]
    assert hist==Counter({0:408,60:156,-60:156}) and alt==0
    assert scalar(tuple(range(6)))==0 and pairs==1123200
    return dict(momentum=p,gram=g,gram_rank=4,ordinary_cyclic_ordered_traces=dict(hist),
                one_nonzero_order=first,fully_alternating_trace=alt,
                sum_squared_ordered_coefficients=pairs,grouped_scalar=0)


def cap_split():
    # Integrate |d rho| on the x=eps and y=delta edges incident to the corner,
    # where rho=x/(x+y) and x,y are independent boundary defining functions.
    out=[]
    for e,d in ((1,1),(1,3),(7,2),(11,4)):
        cap_x=1-Q(e,e+d)
        cap_y=Q(e,e+d)
        assert cap_x==Q(d,e+d) and cap_x+cap_y==1
        out.append(dict(epsilon_over_delta=str(Q(e,d)),
                        on_x_cap=str(cap_x),on_y_cap=str(cap_y)))
    return out


if __name__=='__main__':
    print(json.dumps(dict(shifted_exterior=angular(),ordered_clifford_control=clifford(),
                          relative_corner_caps=cap_split()),indent=2))
