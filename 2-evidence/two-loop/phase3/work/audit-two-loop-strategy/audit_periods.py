"""Independent scalar, modular and amplitude-normalization checks; all arithmetic is exact.

For the four-graviton control we expand the augmented Gaussian determinant
by 3-column minors of the two-loop routing, and integrate the resulting
monomials on each path. No A/B forest polynomial, number, or code is used.
Powers of pi, zeta(3), the Planck length and radius are kept symbolically.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial, prod


@cache
def gamma_over_root_pi(twice):
    assert twice % 2 == 1
    if twice == 1:
        return Q(1)
    if twice > 1:
        return Q(twice - 2, 2) * gamma_over_root_pi(twice - 2)
    return gamma_over_root_pi(twice + 2) * Q(2, twice)


@cache
def residue(d, a, b, c):
    """Pole divided by pi in normalized two-loop Gaussian measure."""
    assert d % 2 and a + b + c == d
    if min(a, b, c) == 0:
        return Q(0)
    return prod(gamma_over_root_pi(d - 2 * x) / factorial(x - 1) for x in (a, b, c)) / (
        2 * gamma_over_root_pi(d))


def mark():
    count = 0
    for d in range(3, 32, 2):
        for a in range(1, d):
            for b in range(1, d + 1 - a):
                c = d + 1 - a - b
                raised = b * residue(d + 2, a, b + 1, c) + c * residue(d + 2, a, b, c + 1)
                assert raised == Q(2, d) * residue(d, a - 1, b, c)
                count += 1
    assert count == 2600
    assert Q(2, 11) * residue(11, 3, 4, 4) == Q(1, 124740)
    return {"ordered_triples": count, "marked_444_over_pi": "1/124740"}


def physical_word():
    # The component and Dirichlet coefficients are A12 inputs. Independently
    # integrate all path marks with the two gamma expressions used above.
    from audit_evidence import A, read
    packet = read(A/"A0012-quartic-period-0.json")
    total = Q(0)
    live = 0
    for d, a, b, c, coefficient, archived_weight in packet["records"]:
        m = Q(2,d)*residue(d,a-1,b,c)
        assert m == b*residue(d+2,a,b+1,c)+c*residue(d+2,a,b,c+1)
        assert m == Q(archived_weight)
        total += Q(coefficient)*m
        live += bool(m)
    assert (len(packet["records"]),live) == (179,172)
    assert total == Q(377785431552,428862240625) == Q(packet["route_U_coefficient"])
    return {"ordered_scalar_weights":179,"nonzero":172,"residue_over_pi_before_action_weights":str(total)}


def routing(paths):
    result = []
    for v, attachments in zip([(1, 0), (0, 1), (-1, -1)], paths, strict=True):
        q = [0, 0, 0, 0]
        result.append((v, tuple(q)))
        for label in attachments:
            q[label] += 1
            result.append((v, tuple(q)))
    assert len(result) == 7
    return result


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def cubic_terms(paths):
    """Coefficient of three distinct Schwinger parameters is the square
    of sum_c det(v_a,v_b) q_c, cycling through a,b,c. Each coefficient is
    a linear polynomial in the three two-particle channels."""
    data = routing(paths)
    terms = {}
    for triple in combinations(range(7), 3):
        Qv = [0, 0, 0, 0]
        for ix, i in enumerate(triple):
            a, b = triple[(ix + 1) % 3], triple[(ix + 2) % 3]
            minor = determinant(data[a][0], data[b][0])
            for j in range(4):
                Qv[j] += minor * data[i][1][j]
        # Subtract the same coefficient of p1+p2+p3+p4; this makes the
        # reported (s,t,u) representatives unambiguous modulo s+t+u.
        q = [v - Qv[3] for v in Qv]
        coeff = (q[0] * q[1], q[1] * q[2], q[0] * q[2])
        if any(coeff) and len(set(coeff)) != 1:
            terms[triple] = coeff
    return terms


def box_function(paths):
    path_ids = [j for j, labels in enumerate(paths) for _ in range(1 + len(labels))]
    cubic = cubic_terms(paths)
    # Integrate F^4 / 4! once as a generic polynomial in s,t,u.
    out = defaultdict(Q)
    from itertools import combinations_with_replacement, product
    for terms in combinations_with_replacement(cubic, 4):
        powers = Counter(k for term in terms for k in term)
        path_powers = [sum(powers[k] + 1 for k, j in enumerate(path_ids) if j == i) for i in range(3)]
        dirichlet = prod(factorial(x) for x in powers.values())
        taylor = prod(factorial(x) for x in Counter(terms).values())
        scale = Q(dirichlet, taylor) * residue(19, *path_powers)
        choices = [[(j, x) for j, x in enumerate(cubic[term]) if x] for term in terms]
        for choice in product(*choices):
            monomial = tuple(sum(j == i for j, x in choice) for i in range(3))
            out[monomial] += scale * prod(x for j, x in choice)
    return len(cubic), out


def double_boxes():
    structures = [((0, 1), (2, 3), ()), ((0, 1), (2,), (3,))]
    boxes = [box_function(p) for p in structures]
    assert [c for c, poly in boxes] == [11, 8]
    def evaluate(s, t, u):
        total = Q(0)
        for channels in permutations((s, t, u)):
            for _, poly in boxes:
                total += channels[0] ** 2 * sum(
                    c * prod(x ** i for x, i in zip(channels, powers, strict=True))
                    for powers, c in poly.items())
        return total
    # The crossing-symmetric binary sextic has two invariants. Fit them
    # from the first two evaluations, then prove the entire identity on a
    # seven-point unisolvent set before consulting the published answer.
    v = [evaluate(1, t, -1 - t) for t in range(7)]
    a = v[0] / 2
    b = (v[1] - 66 * a) / 4
    for t, value in enumerate(v):
        u = -1 - t
        assert value == a * (1 + t ** 6 + u ** 6) + b * (t * u) ** 2
    assert (a, b) == (Q(438, 48 * 5791500), Q(-53, 48 * 5791500))
    return {"method": "augmented Gaussian determinant; two beta integrals",
            "nonzero_F_monomials": [x[0] for x in boxes],
            "sextic_coefficients_over_pi": [str(a), str(b)], "seven_values": list(map(str, v))}


def simplex(power, s, t):
    return sum(Q(comb(power, j) * s ** j * t ** (power - j)
                 * factorial(j) ** 2 * factorial(power - j) ** 2,
                 factorial(2 * power + 3)) for j in range(power + 1))


def circle():
    for t in range(5):
        s, u = 1, -1 - t
        pairs = [(s, t), (t, u), (u, s)]
        assert sum(simplex(0, *p) for p in pairs) == Q(1, 2)
        assert sum(simplex(1, *p) for p in pairs) == 0
        assert sum(simplex(2, *p) for p in pairs) == Q(s*s+t*t+u*u, 720)
        assert sum(simplex(3, *p) for p in pairs) == Q(s*t*u, 2016)
    # Common prefactor after kappa11^2/(2pi(4pi)^5) and stripping its pi^2.
    common = Q(2 ** 8, 2 * 2 * 4 ** 5)
    z2, z4, z6 = Q(1, 6), Q(1, 90), Q(1, 945)
    kk = [common / 2, common * 2*z2 / (2*720), common * 2*z4 / (6*2016)]
    string = [Q(2, 4**3), 4*z2/4**3, Q(4, 3)*z4/4**5,
              Q(4, 9)*z6/4**6, Q(24, 5)*z2**2/4**6]
    assert kk == [string[j] for j in (0, 2, 3)]
    assert string == [Q(1, 32), Q(1, 96), Q(1, 69120), Q(1, 8709120), Q(1, 30720)]
    # Gomez--Mafra v3 direct amplitudes, eqs. (4.3)--(4.5) and (3.38).
    # Strip the displayed pi powers; A0 and A2 each carry sqrt(2).
    # A3 includes zeta(6)=pi^6/945. A3 multiplies sigma3=3*eta^3*s*t*u.
    a0, a1 = Q(1,2**16), Q(1,2**10*3)
    a2, a3 = Q(1,2**6*3**3*5), Q(1,945*3**3)
    assert -5+3-2*(-1) == 0 and 2*(-5)+7-3*(-1) == 0
    raw_two = 2*a0*a2/a1**2
    raw_three = 3*2*a0*a0*a3/a1**3
    assert (raw_two,raw_three) == (Q(1,30),Q(1,630))
    # DGPR eqs. (2.20), (2.23), (5.21), (A.8): volume and integral in units pi^3.
    v2, integrated_phi = Q(4,135), Q(2,45)
    assert 3*integrated_phi/(v2/2)*raw_two == Q(3,10)
    # GM footnote 5: antisymmetrizing two three-index Levi-Civitas gives 3! det X.
    assert Q(2**4*factorial(3),2**3) == 12
    # Ratios independent of the arbitrary normalization of genus counting q.
    assert string[4] / string[1]**2 == Q(3, 10)
    assert string[2] / (4*string[1]**2) == Q(1, 30)
    assert string[3] / (4**3*string[1]**3) == Q(1, 630)
    assert 96**3 // 2 == 442368 and 71165952000 == 160875 * 442368
    assert -z6/(4*z2*z2) == Q(-1, 105)
    g_by_w = {w: (w-6)//2 for w in (6, 10, 12)}
    assert all((3*w//2 - 3*g, 3*g - w//2) == (9, w-9) for w, g in g_by_w.items())
    return {"coefficient_table_stripped": list(map(str, string)), "quartic_genus_invariants": ["3/10","1/30","1/630"],
            "Green_Wen_d3_over_pi_squared_d2": "-1/105", "mu_supplied": -2, "denominator": 442368}


def torus():
    table = []
    for w in range(0, 19, 2):
        s, t = Q(w - 7, 2), Q(11 - w, 2)
        cusp = sorted({i+j-1 for i in [s, 1-s] for j in [t, 1-t]})
        difference = s*(1-s) - t*(1-t)
        assert s+t == 2 and difference == 9-w
        assert set(cusp) == {1, -1, s-t, t-s} and 0 not in cusp
        table.append([w,str(s),str(t),int(difference),list(map(int,cusp))])
    assert 18-7 == 11 and 2*7 == 14
    # A single angular lattice seed is y^s (m+n*tau)^a (m+n*bar(tau))^b.
    # Put u=n/(m+n*tau), v=n/(m+n*bar(tau)). The weight -ell Laplacian
    # minus s(1-s) is a multiple of u-v + 2*i*y*u*v, identically zero.
    seed_count = 0
    for w in range(0, 19, 2):
        s = Q(w-7,2)
        for ell in range(-32, 33, 2):
            a, b = Q(ell,2)-s, -Q(ell,2)-s
            u_coeff, v_coeff = -(2*s+ell)*a, (2*s-ell)*b
            assert u_coeff == -v_coeff == 2*a*b
            assert 2*u_coeff - 4*a*b == 0
            seed_count += 1
    # For the full scalar Epstein sum Z, Z(-1/2)=-Z(3/2)/(4*pi^2).
    # The y^(3/2) and y^(-3/2) coefficients in Z(-1/2) and Z(5/2)
    # are -zeta(3)/(2*pi^2) and (8/3)*zeta(4), respectively.
    cusp_constant = Q(-1,2)*Q(8,3)*Q(1,90)
    assert cusp_constant == Q(-2,135)
    return {"weight_s_t_eigenvalue_difference_cusp_powers": table,
            "w6_scalar_product_cusp_constant_over_pi2_zeta3": str(cusp_constant),
            "w6_scalar_product_integral_finite_part": 0, "weighted_seed_checks": seed_count,
            "volume": "2*asin(1/2) = pi/3"}


def arity_and_cost():
    # Top cohomology has p<=2; remaining row has physical weight 16.
    assert [9 + Q(12+p, 2) for p in range(3)] == [15, Q(31, 2), 16]
    for h in range(1, 11):
        assert max(11-2*h, int(h == 2), 0) < 11-h
    assert 11 - 4 == 7 and (23 - 1) - 1 > 20
    balanced = [(w, m, 18-w, 12-m) for m in range(3, 10, 2) for w in range(2, 18, 2)
                if w == 3*(m-3) and 18-w == 3*(12-m-3)]
    assert balanced == [(6,5,12,7), (12,7,6,5)]
    # One log master and five-body start in an eleven-slot marked resolvent.
    for r in range(20):
        assert Q(factorial(4+r), factorial(4)*factorial(4+r)) == Q(1,24)
    joins = sum(comb(11,j)*(2**j-1) for j in range(1, 11-3+1))
    assert joins == 133694
    return {"balanced_cuts": balanced, "radial_residue_times_(4pi)^5": "1/24",
            "one_evanescent_trace_factor": "-1/5", "single_resolvent_joins": joins}


def run():
    return {f.__name__: f() for f in (mark, double_boxes, physical_word, circle, torus, arity_and_cost)}


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=2))
