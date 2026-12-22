"""One-derivative regular representative of the diffeomorphism-ghost cubic.
Tests the cyclic source derivative via the explicit local homotopy for M_ab.
"""
import json
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod
from E0002_pin import AXES, METRIC, bilinear, gamma_blade, permutation_sign

SPIN = range(32)
I = 10


def metric(inds):
    return prod(METRIC[i] for i in inds)


def plus(out,part,k=1):
    for m,c in part.items():
        out[m] += k*c


def nonzero(data):
    return {k:v for k,v in data.items() if v}


@lru_cache(None)
def gamma_coeff(blade,kind):
    # Bilinear on bosonic lambda, fermionic theta, or lambda-theta.
    if len(set(blade)) != len(blade):
        return {}
    ordered = tuple(sorted(blade))
    s = permutation_sign(blade)
    result = defaultdict(int)
    for right in SPIN:
        where,_ = gamma_blade(ordered,right)
        left = 31 ^ where
        value = s*bilinear(ordered,left,right)
        if kind == 'mixed':
            result[left,right] += value
        elif kind == 'lambda':
            result[tuple(sorted((left,right)))] += value
        elif left != right:
            result[tuple(sorted((left,right)))] += value*(1 if left<right else -1)
    return nonzero(result)


def separated(left,right):
    return {l+r:x*y for l,x in left.items() for r,y in right.items()}


def mixed_product(a,b):
    out = defaultdict(int)
    for (l,u),x in a.items():
        for (m,v),y in b.items():
            if u != v:
                out[tuple(sorted((l,m)))+tuple(sorted((u,v)))] += (1 if u<v else -1)*x*y
    return nonzero(out)


def source_basis(i):
    v,w = defaultdict(int),defaultdict(int)
    for ab in combinations(AXES,2):
        plus(v,separated(gamma_coeff(ab,'lambda'),gamma_coeff(ab+(i,),'theta')),2*metric(ab))
    # Euler multiplication of five-form and four-form; 4! absorbed in W.
    for abcd in combinations(AXES,4):
        plus(w,separated(gamma_coeff(abcd+(i,),'lambda'),gamma_coeff(abcd,'theta')),metric(abcd))
    return nonzero(v),nonzero(w)


def q_adjoint(state):
    out = defaultdict(int)
    for (l,m,u,v),c in state.items():
        for removed,left in [(l,m),(m,l)]:
            if removed != u and removed != v:
                ordered = (removed,u,v)
                out[(left,)+tuple(sorted(ordered))] += c*permutation_sign(ordered)
    return nonzero(out)


def pairing(a,b):
    # Fischer metric on commuting variables, exterior monomials orthonormal.
    return sum(c*b.get(k,0)*(1+int(k[0]==k[1])) for k,c in a.items())


def functional(i):
    v,w = source_basis(i)
    av,aw = q_adjoint(v),q_adjoint(w)
    first = next(iter(av))
    ratio = -Q(av[first],aw[first])
    t = defaultdict(Q)
    plus(t,v)
    plus(t,w,ratio)
    t = nonzero(t)
    assert not q_adjoint(t) and pairing(t,v) != 0
    # Validate the annihilation of the pure-spinor ideal, including thetas.
    for a in AXES:
        test = defaultdict(Q)
        for lm,c in gamma_coeff((a,),'lambda').items():
            for uv in combinations(SPIN,2):
                test[uv] += c*t.get(lm+uv,0)*(1+int(lm[0]==lm[1]))
        assert not nonzero(test)
    return t,v,ratio


def contributions(u,derivative):
    # Constant u and v(0)=0. derivative maps (d,b) to partial_d v^b.
    # D = partial_theta - gamma.theta partial_x; Cederwall's plus sign in Phi.
    leg,source = defaultdict(Q),defaultdict(Q)
    for a,ua in u.items():
        for (d,n),slope in derivative.items():
            # Phi^b_1 = (theta gamma^{bdn} theta) partial_d v_n /4.
            for b in AXES:
                part = separated(gamma_coeff((a,b),'lambda'),gamma_coeff((b,d,n),'theta'))
                plus(leg,part,Q(ua*slope*METRIC[n]*metric((a,b)),4))
            # B0=q0 C. Project B1-delta C; -delta C is the adjoint contribution
            # of the first transferred jet of the antifield, after spacetime IBP.
            part = mixed_product(gamma_coeff((d,),'mixed'),gamma_coeff((a,n),'mixed'))
            plus(source,part,ua*slope*metric((a,n)))
    return nonzero(leg),nonzero(source)


def q_on_fibre(state,z):
    # Test polynomial q0-closure in the pure-spinor quotient at this fibre.
    output = [Q(0)]*32
    for (l,m,u,v),c in state.items():
        k = c*z[l]*z[m]
        output[v] += k*z[u]
        output[u] -= k*z[v]
    return output


def main():
    from E0001_cubic import spinor
    t,v,ratio = functional(I)
    norm = pairing(t,v)
    fixtures = [
        ('translation_rotation',{0:1},{(0,I):1,(I,0):-1},True),
        ('translation_boost',{5:1},{(5,I):1,(I,5):1},True),
        ('shear',{0:1},{(0,I):1},False),
        ('reverse_shear',{0:1},{(I,0):1},False),
        ('dilation',{I:1},{(a,a):1 for a in AXES},False),
    ]
    fibres = [spinor(0,7,1),spinor(0,7,-2,[(3,4,1),(5,8,1),(1,10,-1)]),
              spinor(31,24,3,[(3,10,1),(1,4,1),(0,2,-1)])]
    rows = []
    for name,u,jets,killing in fixtures:
        one,two = contributions(u,jets)
        full = defaultdict(Q)
        plus(full,one)
        plus(full,two)
        left,right = pairing(t,one)/norm,pairing(t,two)/norm
        if killing:
            assert all(not any(q_on_fibre(full,z)) for z in fibres)
        rows.append(dict(fixture=name,vector_row=str(left),dual_jet_row=str(right),
                         sum=str(left+right),component_bracket=sum(v*jets.get((a,I),0) for a,v in u.items()),
                         killing=killing))
    assert rows[0]['sum'] == rows[1]['sum'] and rows[0]['sum'] != '0'
    assert rows[0]['dual_jet_row'] != '0'
    print(json.dumps(dict(functional_axis=I,ratio_W_to_V=str(ratio),Fischer_normalization=str(norm),
            tangent_constraints=11,closure_adjoint=True,rows=rows),indent=2))


if __name__ == "__main__":
    main()
