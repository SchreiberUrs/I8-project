"""Regularized primitive-mark orbit checks in completed and full Epstein units."""
from fractions import Fraction as F
from itertools import product


def reflected(value):
    # xi(z)=xi(1-z). All reflected integer arguments below are positive.
    return max(value, 1-value)


def arguments(s, t, u):
    return (s+t+u-1, s+t-u, s-t+u, -s+t+u)


def gamma_half(k):
    """Gamma(k+1/2)/sqrt(pi), at integral k."""
    result = F(1)
    if k >= 0:
        for j in range(k):
            result *= F(2*j+1, 2)
    else:
        for j in range(k, 0):
            result /= F(2*j+1, 2)
    return result


def power_exponents(s, t):
    return sorted(set(a+b for a, b in product((s, 1-s), (t, 1-t))))


def certificate():
    rows = []
    for w in range(0, 20, 2):
        s, t = F(w-7, 2), F(11-w, 2)
        assert s+t == 2
        difference = s*(1-s)-t*(1-t)
        assert difference == 9-w
        powers = power_exponents(s, t)
        assert 0 in powers and 1 not in powers
        roots = arguments(s, t, F(0))
        pole_count = sum(arg in (0, 1) for arg in roots)
        local_order = 1-pole_count  # the inverse scattering denominator has a simple zero
        assert local_order == (-1 if w in (8, 10) else 0)
        rows.append({"w": w, "s": str(s), "t": str(t), "casimir_difference": str(difference),
                     "Fourier_constant_powers": list(map(str, powers)),
                     "orbit_meromorphic_order_at_zero": local_order})
    sample = arguments(F(-1, 2), F(5, 2), 6)
    assert sorted(map(reflected, sample)) == [3, 5, 7, 9]
    # Conversion from E*(s) E*(t) to full Z(s) Z(t) for s+t=2, in units of pi.
    with_pi = F(4) / (gamma_half(-1)*gamma_half(2))
    assert with_pi == F(-8, 3)
    # xi(3) = zeta(3)/(2*pi), xi(4) = pi^2/90 and xi(2) = pi/6.
    completed_cusp_in_pi_zeta3 = F(1, 2*90)
    full_cusp_in_pi2_zeta3 = with_pi*completed_cusp_in_pi_zeta3
    mark_limit_from_tail = -full_cusp_in_pi2_zeta3/3
    # Independent pole extraction from the four completed zeta arguments.
    roots = arguments(F(-1, 2), F(5, 2), F(0))
    assert list(map(reflected, roots)) == [1, 2, 4, 3]
    mark_limit_from_triple = with_pi*(-2)*F(1, 6)*F(1, 90)*F(1, 2)
    assert full_cusp_in_pi2_zeta3 == F(-2, 135)
    assert mark_limit_from_tail == mark_limit_from_triple == F(2, 405)
    # For (8,10), (s,t)=(1/2,3/2).  xi(1+u)^2 xi(2-u)^2 / xi(2u).
    assert list(map(reflected, arguments(F(1, 2), F(3, 2), 0))) == [1, 2, 2, 1]
    repeated_conversion = F(4)/(gamma_half(0)*gamma_half(1))
    assert repeated_conversion == 8
    residue = repeated_conversion*(-2)*F(1, 6)**2
    assert residue == F(-4, 9)
    # Constant term of the completed Laurent expression in units B B' and c B^2.
    # Use exact, freely variable values for the two leading coefficients of xi at 1 and 2.
    finite_checks = 0
    for c, B, derivative in product([F(-2, 3), F(0), F(5, 11)],
                                     [F(1, 7), F(6, 5)], [F(-8, 3), F(4, 13)]):
        via_triple = -4*c*B**2 - 2*(2*c*B**2 - 2*B*derivative)
        via_cusp = (4*derivative-4*c*B)*B - (2*B)*(2*c*B)
        assert via_triple == via_cusp == 4*B*derivative-8*c*B**2
        finite_checks += 1
    return {"normalization": "E_u primitive, unoriented, y^u coefficient one; xi(s)=pi^(-s/2) Gamma(s/2) zeta(s)",
            "scalar_weight_pairs": rows, "completed_triple_arguments_at_u6_for_6_12": list(map(str, sample)),
            "w6_w12_full_Epstein": {"ordinary_regularized_mean": 0,
                                      "Fourier_y0_in_pi2_zeta3": str(full_cusp_in_pi2_zeta3),
                                      "continued_orbit_limit_in_pi3_zeta3": str(mark_limit_from_triple)},
            "w8_w10_full_Epstein": {"ordinary_regularized_mean": 0,
                                      "continued_orbit_residue_in_pi3": str(residue),
                                      "finite_coefficient_formula_checks": finite_checks},
            "constant_control": {"ordinary_mean_in_pi": "1/3", "continued_orbit_mean": 0}}

