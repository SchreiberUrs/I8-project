"""Exact rational coefficients for the ST first-order comparison; run with -B."""
from fractions import Fraction
from check_forms import check, degree, derivative, diff, limit_process


def scaled(multiplier, terms):
    return [(multiplier * value, word) for value, word in terms]


def variation(terms):
    tangent = {'F': 'A', 'M': 'B', 'C': 'c'}
    return [(value, word[:i] + tangent[symbol] + word[i+1:])
            for value, word in terms for i, symbol in enumerate(word)
            if symbol in tangent]


def main():
    limit_process()
    half = Fraction(1, 2)
    # E and Y are the raw magnetic Euler coefficients. The letter u records
    # a possible Euler-ideal mismatch A - dc in a chosen local body lift.
    degree.update(c=3, Y=8, u=4)
    diff['c'] = [(1, 'A'), (-1, 'u')]
    diff['B'] = [(1, 'X'), (-1, 'AF'), (1, 'Y')]
    anomaly = [(1, 'CX'), (-1, 'BF'), (2, 'MA')]
    second = [(1, 'AM'), (half, 'AFC')]
    constant = [(-half, 'FFC'), (-1, 'MF')]
    first = [(1, 'XC')] + variation(constant)
    expected = [(1, 'XC'), (-1, 'AFC'), (-half, 'FFc'), (-1, 'BF'), (-1, 'MA')]
    check('first coefficient of 4.32 by Leibniz variation', first, expected)
    check('minus three times 4.15 and the positive exact term', first,
          anomaly + scaled(-3, second) + derivative([(half, 'cCF')]) + [(half, 'uFC')])
    check('4.8 minus twice 4.15 retains the magnetic Euler correction', anomaly,
          scaled(2, second) + derivative([(1, 'BC')]) + [(-1, 'YC')])
    check('full transgression at order zero with E0', constant,
          derivative([(1, 'MC')]) + [(-1, 'EC')])
    check('full transgression at order one with both Euler residuals', first,
          derivative([(1, 'BC'), (1, 'Mc')]) + [(-1, 'YC'), (-1, 'Ec'), (-1, 'Mu')])
    check('4.31, first twelve-form coefficient', [(1, 'XF')] + variation([(-half, 'FFF')]),
          [(1, 'XF'), (-3 * half, 'AFF')])
    # With powers of (2*pi)^-1 suppressed, use p1=-tr(R^2)/2 and
    # p2=((tr R^2)^2 - 2 tr R^4)/8. Check the two coefficients of 192 I8.
    coeff_tr4 = Fraction(192, 48) * Fraction(-2, 8)
    coeff_tr2_squared = Fraction(192, 48) * (Fraction(1, 8) - Fraction(1, 16))
    assert (coeff_tr4, coeff_tr2_squared) == (-1, Fraction(1, 4))
    print('PASS trace normalization 192 (2*pi)^4 I8 = -X8')


if __name__ == '__main__':
    main()
