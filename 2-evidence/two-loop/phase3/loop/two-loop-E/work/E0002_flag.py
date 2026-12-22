"""Exact integration on the resolved projective spinor and its exceptional quadric.
The two integrations have separate tangent lists. No Track C code is imported.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod
import json


def fixed_point_integrals(axes):
    total, mixed, count = Q(0), [Q(0) for _ in range(16)], 0
    for chosen in combinations(range(5), 2):
        remaining = [axes[i] for i in range(5) if i not in chosen]
        transverse = [0] + remaining + [-a for a in remaining]
        for signs in product((1, -1), repeat=2):
            plane = [axes[i]*s for i, s in zip(chosen, signs)]
            ell = -sum(plane)
            base = [v-u for u in plane for v in transverse] + [ell]
            assert len(base) == 15 and all(base)
            triples = list(product((1, -1), repeat=3))
            spin = {s: Q(sum(plane) + sum(a*b for a, b in zip(s, remaining)), 2)
                    for s in triples}
            for s in triples:
                h = -spin[s]
                opposite = tuple(-v for v in s)
                tangent_projective = [spin[t]-spin[s] for t in triples if t != s]
                tangent_quadric = [spin[t]-spin[s] for t in triples if t != s and t != opposite]
                assert len(tangent_projective) == 7 and len(tangent_quadric) == 6
                euler_x = prod(base)*prod(tangent_projective)
                euler_e = prod(base)*prod(tangent_quadric)
                assert euler_x and euler_e and euler_x/euler_e == 2*h-ell
                total += h**22/euler_x
                for j in range(16):
                    mixed[j] += h**(21-j)*ell**j/euler_e
                count += 1
    assert count == 320 and all(x.denominator == 1 for x in [total]+mixed)
    return int(total), [int(x) for x in mixed]


def multiply_linear(polynomial, a, b):
    result = [Q(0) for _ in range(len(polynomial)+1)]
    for j, c in enumerate(polynomial):
        result[j] += c*a
        result[j+1] += c*b
    return result


def flag_degree_polynomial():
    # Weyl dimension for the type B5 flag: h = omega_5, ell = omega_2.
    h, ell = [Q(1,2)]*5, [1,1,0,0,0]
    rho = [Q(9-2*i,2) for i in range(5)]
    roots = []
    for i in range(5):
        roots.append([int(k==i) for k in range(5)])
        for j in range(i+1,5):
            roots.extend([[int(k==i)+sign*int(k==j) for k in range(5)] for sign in (1,-1)])
    dot = lambda a,b: sum(u*v for u,v in zip(a,b))
    result = [Q(1)]
    for root in roots:
        a,b,d = dot(h,root), dot(ell,root), dot(rho,root)
        if a or b:
            result = multiply_linear(result, Q(a,d), Q(b,d))
    assert len(result) == 22
    return [v*factorial(21)/comb(21,j) for j,v in enumerate(result)]


def main():
    first = fixed_point_integrals([2,6,14,34,82])
    second = fixed_point_integrals([4,10,26,62,146])
    d, mixed = first
    assert first == second and list(map(Q,mixed))+[Q(0)]*6 == flag_degree_polynomial()
    raw = [Q(v,2**(j+1)) for j,v in enumerate(mixed)]
    assert sum(raw) == d and d > 0
    # The pin consumes the barred normal. For t^4 dt dbar(t)/bar(t) with
    # t^a bar(t)^b, angular invariance requires a+5=b; the pole at u=0 needs b=0.
    selected = lambda a,b: int(a+5 == b and b == 0)
    assert selected(-5,0) == 1 and selected(-1,0) == selected(-6,-1) == 0
    # In t' = c t/(1+k t), dt'/t' = dt/t - k dt/(1+k t).
    # The coefficient remains 1 for nonzero c and arbitrary k, including
    # when exponent choices lead to spurious power terms.
    for c,k in [(Q(2,3),5),(Q(-7,4),-3)]:
        for t in [Q(1,10),Q(1,17)]:
            tp, jac = c*t/(1+k*t), c/(1+k*t)**2
            assert jac/tp == 1/t - k/(1+k*t)
    print(json.dumps(dict(p_fixed=320, degree_bulk=d, flag_mixed=mixed,
        integrated_half_curvatures=list(map(str,raw)),
        signed_normalized=sum(raw)/d == 1, wrong_double_volume_read=selected(-1,0),
        wrong_no_half_curvature=str(sum(Q(v,2) for v in mixed)/d),
        wrong_drop_j15=str(sum(raw[:-1])/d)), indent=2))


if __name__ == "__main__":
    main()
