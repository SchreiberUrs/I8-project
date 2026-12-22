"""Independent controls for the compact two-loop normal-polarization kernels.

The heat split uses Poisson summation at t=1. The other evaluation is through
the Dedekind eta product. All computations are small and use the standard library.
"""
import cmath
from fractions import Fraction as F
from math import exp, log, pi, sqrt


def eta_derivative_at_zero(g):
    a, b, c = g
    d = sqrt(a * c - b * b)
    tau = complex(b / a, d / a)
    q = cmath.exp(2j * pi * tau)
    log_abs_eta = -pi * tau.imag / 12 + sum(log(abs(1 - q ** n)) for n in range(1, 35))
    return log(a) - log(4 * pi * pi) - 4 * log_abs_eta


def exponential_integral(x):
    # For the fixtures all x exceed 1. The discarded u>48 tail is < exp(-48-x)/x.
    def f(u):
        return exp(-u) / (x + u)

    def adapt(left, right, fl, fm, fr, whole, tol):
        mid = (left + right) / 2
        f1, f2 = f((left + mid) / 2), f((mid + right) / 2)
        s1 = (mid - left) * (fl + 4 * f1 + fm) / 6
        s2 = (right - mid) * (fm + 4 * f2 + fr) / 6
        err = s1 + s2 - whole
        if abs(err) <= 15 * tol:
            return s1 + s2 + err / 15
        return adapt(left, mid, fl, f1, fm, s1, tol / 2) + adapt(mid, right, fm, f2, fr, s2, tol / 2)

    left, right = 0., 48.
    fl, fm, fr = f(left), f(24.), f(right)
    return exp(-x) * adapt(left, right, fl, fm, fr, 8 * (fl + 4 * fm + fr), 2e-12)


def heat_derivative_at_zero(g):
    a, b, c = g
    d = sqrt(a * c - b * b)
    value = -1 / d - 0.5772156649015329 - log(pi)
    for i in range(-6, 7):
        for j in range(-6, 7):
            if i == j == 0:
                continue
            x = pi * (a * i * i + 2 * b * i * j + c * j * j)
            y = pi * (c * i * i - 2 * b * i * j + a * j * j) / (d * d)
            if x < 42:
                value += exponential_integral(x)
            value += exp(-y) / (d * y)
    return value


def check():
    for g in [(1., 0., 1.), (1.3, .27, 1.7), (.85, -.22, 1.21)]:
        eta = eta_derivative_at_zero(g)
        heat = heat_derivative_at_zero(g)
        assert abs(eta - heat) < 3e-12, (g, eta, heat)
        assert abs(eta_derivative_at_zero(tuple(3*x for x in g)) - eta - log(3)) < 2e-14
        a, b, c = g
        t = .0005
        # Rank-one second differential identity on the space of binary quadrics.
        mixed = sum(i*j*eta_derivative_at_zero((a+i*t,b,c+j*t)) for i in (-1,1) for j in (-1,1))/(4*t*t)
        pure = (eta_derivative_at_zero((a,b-t,c)) + eta_derivative_at_zero((a,b+t,c)) - 2*eta)/(t*t)
        assert abs(mixed - pure / 4) < 1e-6
        print("G", g, "Epstein zeta derivative", round(eta, 12), "heat difference", "%.2g" % abs(heat - eta))
    # Rational finite rotation in a two-normal spin plane, of infinite order.
    cs, ss = F(3, 5), F(4, 5)
    assert (cs*cs-ss*ss, 2*cs*ss) == (F(-7, 25), F(24, 25))


if __name__ == "__main__":
    check()
