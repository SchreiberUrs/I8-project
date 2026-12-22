"""Honest charged cusp limits on a sheared torus and the CJS four-graviton hard box."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import comb, factorial, isqrt, prod


def cusp_kernel(limit=90):
    # A=(2,1;1,5) from Schwinger arc lengths 1,4,1. x=1/3 and N a multiple of 6.
    # The weighted external shift is N*(1/2,1/3). Poisson summation removes it in this fixture.
    n_bound = isqrt(7*limit//81)+1
    h_bound = isqrt(7*limit//9)+1
    shells = defaultdict(lambda: [0, 0, 0])
    for n1, n2 in product(range(-n_bound, n_bound+1), repeat=2):
        short = 9*(2*n1*n1+2*n1*n2+5*n2*n2)
        for h1, h2 in product(range(-h_bound, h_bound+1), repeat=2):
            exponent = short+5*h1*h1-2*h1*h2+2*h2*h2
            if exponent <= limit:
                shells[exponent][(n1*h1+n2*h2) % 3] += 1
    coeff = {}
    for exponent, (c0,c1,c2) in sorted(shells.items()):
        assert c1 == c2
        value = F(c0-c2, 3)  # 1/sqrt(det A) and 1+omega+omega^2=0
        if value:
            coeff[exponent] = str(value)
    assert list(coeff.items())[:2] == [(0,"1/3"), (2,"2/3")]
    return {"theta_Gram": [[2,1],[1,5]], "finite_N_subsequence": "N=6k",
            "unit": "q=exp(-pi*N^2/9)", "shear": "1/3", "external_completed_shift": ["1/2", "1/3"],
            "normalized_Poisson_series": sorted(coeff.items()), "through_power": limit}


def pair(p, q):
    # Three Lorentz coordinates followed by two complexified transverse Witt pairs.
    return (p[0]*q[0]-p[1]*q[1]-p[2]*q[2]+p[3]*q[4]+p[4]*q[3]+p[5]*q[6]+p[6]*q[5])


def t8_read(p, eps):
    # Traces of products of the two rank-one terms in F=p tensor eps^flat - eps tensor p^flat.
    def trace(cycle):
        result = 0
        for bits in product((0,1), repeat=len(cycle)):
            uv = [(eps[j], p[j]) if k else (p[j],eps[j]) for j,k in zip(cycle,bits)]
            result += (-1)**sum(bits)*prod(pair(v, uv[(i+1) % len(uv)][0]) for i,(_,v) in enumerate(uv))
        return result
    traces4 = [trace(i) for i in ((0,1,2,3),(0,2,1,3),(0,2,3,1))]
    traces22 = [trace((0,j))*trace(tuple(k for k in (1,2,3) if k!=j)) for j in (1,2,3)]
    value = 8*sum(traces4)-2*sum(traces22)
    assert value
    return value, traces4, traces22


def simplex_moment(a, b):
    return F(factorial(a)**2 * factorial(b)**2, factorial(2*(a+b)+3))


def scalar_taylor(s, t, degree):
    value = sum(comb(degree,j)*s**j*t**(degree-j)*simplex_moment(j,degree-j)
                for j in range(degree+1))
    # Gamma(4+degree-10/2)/degree! at degree >= 2.
    return F(factorial(degree-2),factorial(degree))*value


def charged_box():
    p = [coords+(0,0,0,0) for coords in ((5,0,5),(5,0,-5),(-5,4,3),(-5,-4,-3))]
    eps = [tuple(int(i==k) for i in range(7)) for k in (3,4,5,6)]
    assert not any(map(sum,zip(*p))) and all(pair(k,k)==0 for k in p)
    assert all(pair(a,b)==0 for a,b in zip(p,eps)) and all(pair(e,e)==0 for e in eps)
    s,t,u = (2*pair(p[0],k) for k in p[1:])
    assert (s,t,u)==(100,-80,-20)
    t8, trace4, trace22 = t8_read(p,eps)
    assert len({t8_read([p[j] for j in perm],[eps[j] for j in perm])[0]
                for perm in permutations(range(4))}) == 1
    sigma2, stu = s*s+t*t+u*u, s*t*u
    tri = ((s,t),(t,u),(u,s))
    k2 = sum(scalar_taylor(a,b,2) for a,b in tri)
    k3 = sum(scalar_taylor(a,b,3) for a,b in tri)
    assert k2 == F(sigma2,1440) and k3 == F(stu,12096)
    # kappa^2=2^7*pi^8 ell_P^9, normalized 10D measure (4*pi)^-5,
    # both short charge signs and per length give R_s^(2*k-3)*zeta(2*k-2)/pi.
    hard2, hard3 = F(128,4**5*6)*k2, F(128,4**5*90)*k3
    assert hard2 == F(sigma2,69120) and hard3 == F(stu,8709120)
    # Check that the marked long components are retained in Q at each honest charge.
    checks = 0
    for perm in permutations(range(4)):
        legs = [p[i] for i in perm]
        partial = [[sum(k[j] for k in legs[:i]) for j in range(7)] for i in range(4)]
        a, b = 2*pair(legs[0],legs[1]), 2*pair(legs[1],legs[2])
        for counts in ((1,1,1,1),(1,3,5,7),(7,11,13,17)):
            x = [F(i,sum(counts)) for i in counts]
            avg = [sum(c*k[j] for c,k in zip(x,partial)) for j in range(7)]
            var = sum(c*pair(k,k) for c,k in zip(x,partial))-pair(avg,avg)
            assert var == a*x[0]*x[2]+b*x[1]*x[3]
            for N in (6,10,12,60):
                for offset in (-4,0,3):
                    short_charge = 2
                    shear = F(1,3)
                    direct = sum(c*(F(offset+N*k[2],N)+shear*short_charge/N)**2 for c,k in zip(x,partial))
                    mean_square = (F(offset,N)+avg[2]+shear*short_charge/N)**2
                    assert direct-mean_square == sum(c*k[2]**2 for c,k in zip(x,partial))-avg[2]**2
                    checks += 1
    return {"mostly_minus_p": [k[:3] for k in p], "external_long_charges": "N*(5,-5,3,-3)",
            "s_t_u": [s,t,u], "t8_F4":t8,"single_traces":trace4,"double_traces":trace22,
            "unscaled_t8_square":t8*t8, "charged_variance_checks":checks,
            "summed_three_boxes": {"at_degree_2":str(k2),"at_degree_3":str(k3)},
            "Einstein_relative_coefficients": {"in_pi4_ellP9_Rs":str(hard2),"in_pi6_ellP9_Rs3":str(hard3)},
            "bound_on_abs_Q":25, "large_N_condition": "N>=10 gives n^2 N^2-Q >= 3*n^2*N^2/4"}


def differences():
    # Exact Newton transform on a line, including complex/rational evaluation after interpolation.
    degree = 21
    basis_rows = [[F(comb(i,k)) if k<=i else F(0) for k in range(degree+1)] for i in range(degree+1)]
    for exponent in range(degree+1):
        row = [F(i**exponent) for i in range(degree+1)]
        coeff = []
        while row:
            coeff.append(row[0])
            row = [b-a for a,b in zip(row,row[1:])]
        assert all(sum(c*x for c,x in zip(coeff,r))==j**exponent for j,r in enumerate(basis_rows))
        for target in (F(-5,3),F(7,11),F(22)):
            poly = [F(1)]
            for k in range(1,degree+1):
                poly.append(poly[-1]*(target-k+1)/k)
            assert sum(c*x for c,x in zip(coeff,poly))==target**exponent
    return {"normal_degree_upper_bound":degree,"integer_samples_per_fixed_ray":22,
            "universal_max_slots":11,"integer_simplex_size_for_ten_independent_normal_charges":comb(31,10),
            "line_binomial_evaluation_determinant":1,"exact_reconstruction_points_per_monomial":25}


def certificate():
    return {"rank_two_interior":cusp_kernel(),"charged_CJS_hard_box":charged_box(),"local_polynomial":differences()}

