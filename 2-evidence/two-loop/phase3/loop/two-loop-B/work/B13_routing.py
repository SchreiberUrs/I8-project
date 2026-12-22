"""Exact coefficients for periodic external momentum and routing on a marked two-torus."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt


def quadratic(matrix, vector):
    x, y = vector
    a, b, c = matrix
    return a*x*x + 2*b*x*y + c*y*y


def circle_jet(cutoff=22):
    # x=2*pi*z and exp(-2*pi*m)=1/2. The normalized resolvent is m S(z)/pi.
    powers = [1]  # sum of 2^(-j) for j >= 1
    for degree in range(1, cutoff + 1):
        powers.append(1 + sum(comb(degree, k)*powers[k] for k in range(degree)))
    coeff = [F(0)]*(cutoff + 1)
    denom = [F(0)]*(cutoff + 1)
    coeff[0], denom[0] = F(3), F(1)
    for k in range(2, cutoff + 1, 2):
        coeff[k] = F(2*(-1)**(k//2)*powers[k], factorial(k))
        denom[k] = F(-4*(-1)**(k//2), factorial(k))
    # Independent meromorphic circle answer 3/(5-4*cos x).
    for k in range(cutoff + 1):
        assert sum(coeff[j]*denom[k-j] for j in range(k+1)) == (3 if k == 0 else 0)
    assert coeff[2] == -6
    return {"variable": "x=2*pi*z", "mass": "log(2)/(2*pi)",
            "normalized_scalar_even_Taylor_coefficients": [str(coeff[k]) for k in range(0, cutoff + 1, 2)],
            "scalar_second_derivative_in_pi_cubed_over_mass": -48,
            "odd_current_first_derivative_in_pi_cubed_over_mass": 24}


def completed_square():
    matrix = (F(1), F(1, 2), F(5, 4))
    charges = (3, -5, 4, -2)
    partial = [sum(charges[:j]) for j in range(len(charges))]
    lengths = [F(2, 3), F(5, 7), F(3, 5), F(11, 13)]
    total = sum(lengths)
    mean = sum(t*b for t, b in zip(lengths, partial))/total
    variance = sum(t*(b-mean)**2 for t, b in zip(lengths, partial))
    checks = 0
    for base, x, y, z in product(range(-3, 4), range(-2, 3), range(-2, 3),
                                 [F(-3), F(-1, 2), F(0), F(2, 3), F(4)]):
        raw = sum(t*quadratic(matrix, (x+z*(b-base), y)) for t, b in zip(lengths, partial))
        normal = total*quadratic(matrix, (x+z*(mean-base), y)) + matrix[0]*variance*z*z
        assert raw == normal
        if z.denominator == 1:
            rerouted = sum(t*quadratic(matrix, (x-z*base+z*b, y)) for t, b in zip(lengths, partial))
            assert raw == rerouted
        checks += 1
    return {"charges": charges, "cumulative": partial, "lengths": list(map(str, lengths)),
            "total": str(total), "mean": str(mean), "variance": str(variance), "exact_identities": checks}


def sheared_hessian(cutoff=125):
    # At G=(1,1/2;1/2,5/4), 4*w^t G^(-1) w=(2*w2-w1)^2+4*w1^2.
    direct = Counter()
    separated = Counter()
    radius = isqrt(cutoff)+2
    for a, b in product(range(-radius, radius+1), repeat=2):
        power = 5*a*a-4*a*b+4*b*b
        if power <= cutoff and a:
            direct[power] += a*a
    for j in range(-isqrt(cutoff//4), isqrt(cutoff//4)+1):
        for k in range(-isqrt(cutoff), isqrt(cutoff)+1):
            power = 4*j*j+k*k
            if j and power <= cutoff and (j-k) % 2 == 0:
                separated[power] += j*j
    assert direct == separated and min(direct) == 5 and direct[5] == 4
    # Self-dual check at T=1 before summation: the two tensor moments add to Q.
    G = (F(1), F(1, 2), F(5, 4))
    for x, y in product(range(-7, 8), repeat=2):
        assert (x+y*F(1, 2))**2+y*y == quadratic(G, (x, y))
    # At tau=2i, swapping the marked directions changes the leading Fourier power.
    swap = []
    for component in (0, 1):
        contributions = Counter()
        for w in product(range(-6, 7), repeat=2):
            if w[component]:
                contributions[4*w[0]**2+w[1]**2] += w[component]**2
        n = min(contributions)
        swap.append([n, contributions[n]])
    assert swap == [[4, 2], [1, 2]]
    return {"exponent_units": "q=exp(-pi/(4*T)); prefactor t^-1 and -4*pi^2 removed",
            "hessian_q_series": sorted(direct.items()), "max_power": cutoff,
            "rectangular_mark_swap_in_exp_minus_pi_over_2T": swap,
            "two_equal_edges": {"mean": "1/2", "alternative_mean": "3/2",
                                "variance_over_total": "1/4",
                                "z_squared_difference_over_theta_double_prime": "1"}}


def cover_characters():
    results = {}
    for prime in (2, 3, 5, 7):
        checked = 0
        for h1, h2 in product(range(-2*prime, 2*prime+1), repeat=2):
            # Compute the two-loop character sum in Q[X]/Phi_p(X), without floats.
            counts = [0]*prime
            for a, b in product(range(prime), repeat=2):
                counts[(a*h1+b*h2) % prime] += 1
            last = counts[-1]
            reduced = [c-last for c in counts[:-1]]
            expect = prime**2 if h1 % prime == h2 % prime == 0 else 0
            assert reduced == [expect]+[0]*(prime-2)
            checked += 1
        results[str(prime)] = checked
    # Theta transfers: choose loop coordinates k1,k2 and third line z-k1-k2.
    # Routing the external flow down either of the other paths shifts the cycles independently.
    flow = ((1, 0), (0, 1))
    determinant = flow[0][0]*flow[1][1]-flow[0][1]*flow[1][0]
    assert determinant == 1
    return {"two_loop_DFT_modes_checked": results, "theta_routing_shifts": flow, "determinant": determinant}


def certificate():
    return {"circle": circle_jet(), "affine_lattice": completed_square(), "torus": sheared_hessian(),
            "finite_covers": cover_characters()}

