"""Exact Schwinger-collapse and resolvent identities. Residues are in units of pi."""
from fractions import Fraction as F
from math import factorial, gcd
from functools import lru_cache


@lru_cache(None)
def gamma_half(n):
    """Gamma(n+1/2)/sqrt(pi)."""
    value = F(1)
    if n >= 0:
        for k in range(n):
            value *= F(2*k + 1, 2)
    else:
        for k in range(n, 0):
            value /= F(2*k + 1, 2)
    return value


def sunset(d, a, b, c):
    if a*b*c == 0:
        return F(0)
    assert min(a, b, c) > 0 and a+b+c == d and d % 2
    half = (d-1)//2
    numerator = gamma_half(half-a)*gamma_half(half-b)*gamma_half(half-c)
    den = 2*gamma_half(half)*factorial(a-1)*factorial(b-1)*factorial(c-1)
    return numerator/den


def check_path_mark(d):
    count = 0
    for a in range(1, d):
        for b in range(1, d+1-a):
            c = d+1-a-b
            raised = b*sunset(d+2, a, b+1, c) + c*sunset(d+2, a, b, c+1)
            removed = F(2, d)*sunset(d, a-1, b, c)
            assert raised == removed
            count += 1
    return count


def add(x, y):
    return tuple(tuple(a+b for a, b in zip(xr, yr)) for xr, yr in zip(x,y))


def mul(x,y):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*y)) for row in x)


def scale(q,x):
    return tuple(tuple(q*a for a in row) for row in x)


def transpose(x):
    return tuple(zip(*x))


def inv(x):
    (a,b),(c,d) = x
    return scale(1/F(a*d-b*c), ((d,-b),(-c,a)))


def resolvent_check():
    k = ((5,1),(1,4))
    p = ((2,1),(1,3))
    jac = ((3,-2),(1,4))
    unit = ((1,0),(0,1))
    sj = transpose(jac)
    for shift in [F(3,5),F(7,4),F(0)]:
        g = inv(add(k,scale(shift,p)))
        kinetic_variation = scale(-1,add(mul(k,jac),mul(sj,k)))
        open_line = scale(-1,mul(mul(g,kinetic_variation),g))
        inside = add(mul(p,jac),mul(sj,p))
        resolved = add(add(mul(jac,g),mul(g,sj)),scale(-shift,mul(mul(g,inside),g)))
        assert open_line == resolved
        assert mul(k,g) == add(unit,scale(-shift,mul(p,g)))
        assert mul(g,k) == add(unit,scale(-shift,mul(g,p)))
    # Strict first-order free propagator with mixed gamma components.
    dirac = ((2,3),(3,-2))
    momentum_square = 13
    shift = F(7,3)
    kinetic_weight = scale(F(1,momentum_square),dirac)
    g0 = scale(1/(momentum_square+shift),dirac)
    assert mul(kinetic_weight,g0) == scale(1/(momentum_square+shift),unit)
    assert mul(g0,kinetic_weight) == mul(kinetic_weight,g0)


def external_sunset(d, a, b, c):
    """External p sunset residue in units pi*(p^2)^(d-a-b-c)."""
    n = d-a-b-c
    assert n >= 0 and d % 2
    half = (d-1)//2
    gammas = gamma_half(half-a)*gamma_half(half-b)*gamma_half(half-c)
    den = (2*factorial(n)*factorial(a-1)*factorial(b-1)*factorial(c-1)
           * gamma_half(3*half+1-a-b-c))
    return (-1)**n*gammas/den


def source_fixtures():
    # The line term has coefficient +1/6 per path. Sum T_i * Omega_i = 2.
    line = external_sunset(11,1,1,1)/3
    for t in [(1,2,3),(F(3,5),F(7,4),F(11,9))]:
        u = t[0]*t[1]+t[1]*t[2]+t[2]*t[0]
        per_path = [F(t[j]*(sum(t)-t[j]),u) for j in range(3)]
        assert sum(per_path) == 2
        assert sum(per_path)*external_sunset(11,1,1,1)/6 == line
    # The two endpoint variations give -1/3 for each of the three paths.
    endpoint = -2*external_sunset(13,1,2,1)
    assert line == gamma_half(4)**3/(6*factorial(8)*gamma_half(13))
    assert endpoint == gamma_half(5)**2*gamma_half(4)/(factorial(9)*gamma_half(15))
    print("Full weight-20 Ward controls, coefficients in units of pi:",
          "line =",line,"endpoint =",endpoint)


def scalar_prime_bound():
    tested = 0
    archive_primes = 1009*1013*65537
    for d in range(3,70,2):
        for a in range(1,d):
            for b in range(1,d+1-a):
                c = d+1-a-b
                marker = F(2,d)*sunset(d,a-1,b,c)
                assert gcd(marker.denominator,archive_primes)==1
                tested += 1
    print("Scalar denominator bound D<=69:",tested,
          "ordered indices avoid all three archive primes.")


if __name__ == "__main__":
    scalar_prime_bound()
    source_fixtures()
    counts = [(d,check_path_mark(d)) for d in range(3,32,2)]
    assert dict(counts)[11] == 55
    demo = 8*sunset(13,4,4,5)
    assert demo == F(1,124740)
    resolvent_check()
    print("Path insertion vs collapsed power:", sum(c for d,c in counts),
          "ordered scalar tests in odd dimensions 3 through 31.")
    print("At D=11 all 55 ordered triples pass. Marked (4,4,4) =", demo, "times pi.")
    print("The two resolvent laws hold at three unequal noncommuting examples "
          "and the first-order Dirac propagator cancels its kinetic weight.")

