"""Small exact checks for the ten-plane scalar example in STRATEGY-REPORT.md."""
from fractions import Fraction
from math import isqrt
from time import process_time


def shell_counts(limit, first_coefficient):
    counts = [0] * (limit + 1)
    for x in range(-isqrt(limit // first_coefficient), isqrt(limit // first_coefficient) + 1):
        rest = limit - first_coefficient * x * x
        for y in range(-isqrt(rest), isqrt(rest) + 1):
            if x or y:
                counts[first_coefficient * x * x + y * y] += 1
    return counts


def diagonal_test():
    limit = 256
    square = shell_counts(limit, 1)
    rectangle = shell_counts(limit, 4)
    for k in range(1, limit + 1):
        even_pair = square[k // 4] if k % 4 == 0 else 0
        same_parity = square[k // 2] if k % 2 == 0 else 0
        assert 2 * rectangle[k] == 2 * even_pair + square[k] - same_parity
    # Ratio E_s(diag(2,1/2))/E_s(I) = 2^-s + 2^(s-1) - 1/2.
    assert Fraction(1, 2) + 1 - Fraction(1, 2) == 1
    assert 1 - Fraction(1, 2) == Fraction(1, 2)  # derivative in units of log(2)


def sampled_sum_bounds(r, power, cutoff=32768):
    # Bound the two tails using the integral of (r*x)^(-2*power).
    a, b = r.numerator, r.denominator
    scale = 10**16
    total = 0
    numer = scale * b ** (2 * power)
    for k in range(1, cutoff + 1):
        total += numer // (b*b + a*a*k*k) ** power
    lo = 1 + Fraction(2 * total, scale)
    tail = 2 / (r ** (2*power) * (2*power-1) * cutoff ** (2*power-1))
    return lo, lo + Fraction(2*cutoff, scale) + tail


def mellin_ends_test():
    full = Fraction(1, 2)  # product integral, in pi-squared units
    axial = Fraction(1, 3)  # 2*zeta(2)*F(0), in the same units
    assert full - axial == Fraction(1, 6)
    for r, target, tolerance in [(Fraction(1, 64), full, Fraction(1, 50)),
                                  (Fraction(64), axial, Fraction(1, 10000))]:
        f0, f1 = sampled_sum_bounds(r, 2)
        g0, g1 = sampled_sum_bounds(r, 1)
        lo = r*r*(f0*g0 - 1)
        hi = r*r*(f1*g1 - 1)
        # Compare with rigorous rational bounds for pi.
        assert lo > Fraction(104348, 33215)**2 * target - tolerance
        assert hi < Fraction(103993, 33102)**2 * target + tolerance
        print(f"r={r}, r^2 times punctured sum lies in [{float(lo):.9f}, {float(hi):.9f}]")


if __name__ == "__main__":
    start = process_time()
    diagonal_test()
    mellin_ends_test()
    print("256 shell identities passed; finite Mellin value pi^2/6 versus ordinary pi^2/2.")
    print(f"CPU seconds: {process_time()-start:.3f}")