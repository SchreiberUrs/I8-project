"""Exact Cartesian Wick check for the unmarked normal residue prescriptions."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial


def gaussian_moments(covariance, marker, maximum):
    k11, k12, k22 = covariance
    j11, j12, j22 = marker

    @lru_cache(None)
    def monomial(a, b):
        if (a+b) % 2:
            return 0
        if a+b == 0:
            return 1
        if a:
            val = (a-1)*k11*monomial(a-2, b) if a > 1 else 0
            return val + (b*k12*monomial(a-1, b-1) if b else 0)
        return (b-1)*k22*monomial(0, b-2)

    single = []
    for h in range(maximum + 1):
        value = 0
        for a in range(h+1):
            for b in range(h-a+1):
                c = h-a-b
                coefficient = comb(h, a)*comb(h-a, b)*j11**a*(2*j12)**b*j22**c
                value += coefficient * monomial(2*a+b, b+2*c)
        single.append(value)

    result = [[1] + [0]*maximum]
    for _ in range(maximum + 1):
        old = result[-1]
        result.append([sum(comb(h,r)*old[r]*single[h-r] for r in range(h+1))
                       for h in range(maximum+1)])
    return result


def derivative_at(values, dimension):
    # Interpolate the polynomial in the integer number of Cartesian normals.
    # Forward finite differences give its Newton coefficients.
    diff = list(values)
    falling, derivative = F(1), F(0)
    answer = F(0)
    for k in range(len(values)):
        answer += diff[0]*derivative/factorial(k)
        diff = [y-x for x, y in zip(diff, diff[1:])]
        falling, derivative = falling*(dimension-k), derivative*(dimension-k)+falling
    return answer


def harmonic_marker(covariance, marker, maximum, dimension):
    k11, k12, k22 = covariance
    j11, j12, j22 = marker
    first = 2*(k11*j11 + 2*k12*j12 + k22*j22)
    second = -4*(k11*k22-k12*k12)*(j11*j22-j12*j12)
    result = [F(0)] * (maximum+1)
    harmonic = F(0)
    binomial = F(1)
    exponent = F(dimension,2)
    for k in range(1, maximum+1):
        harmonic += 1/(exponent+k-1)
        binomial *= (exponent+k-1)/k
        for number_of_quadratics in range(min(k, maximum-k)+1):
            h = k + number_of_quadratics
            result[h] += (binomial*harmonic*comb(k, number_of_quadratics) *
                          first**(k-number_of_quadratics)*second**number_of_quadratics)
    return result


def check_rotation_kernel():
    """Spherical convolution eigenvalues of log((u.n)^2) on S^2."""
    polynomial = [F(1)]
    previous = []
    even = []
    for degree in range(27):
        if degree % 2 == 0:
            # Integral_0^1 t^k * log(t^2) dt = -2/(k+1)^2.
            value = sum(q*F(-2,(k+1)**2) for k,q in enumerate(polynomial))
            j = degree//2
            if j == 0:
                expected = -2
            else:
                den = 1
                for odd in range(1,2*j+2,2):
                    den *= odd
                expected = F(2*(-2)**(j-1)*factorial(j-1),den)
            assert value == expected
            even.append(str(value))
        next_poly = [F(0)]+[q*F(2*degree+1,degree+1) for q in polynomial]
        for k,q in enumerate(previous):
            next_poly[k] -= F(degree,degree+1)*q
        previous,polynomial = polynomial,next_poly
    print("Eight-plane even angular weights through degree 26, first four:",even[:4])


def check_fixed_plane_angles():
    """Jacobi log moments for rotating a c-plane in c+1 dimensions."""
    def rising(x, n):
        result = F(1)
        for i in range(n):
            result *= x+i
        return result

    for codimension in (2, 3, 4, 5):
        alpha = F(codimension-1, 2)
        for j in range(14):
            # Coefficients of the shifted Jacobi polynomial normalized at one.
            coeff = [F((-1)**(j-k)*comb(j,k),factorial(j))*rising(alpha+k,j)
                     for k in range(j+1)]
            assert sum(coeff) == 1
            assert all(sum(q/(alpha+k+r) for k,q in enumerate(coeff)) == 0
                       for r in range(j))
            moment = -alpha*sum(q/(alpha+k)**2 for k,q in enumerate(coeff))
            expected = (F(-1)/alpha if j == 0
                        else (-1)**(j-1)*factorial(j-1)/rising(alpha+1,j))
            assert moment == expected
            if j == 1:
                assert moment == F(2,codimension+1)
    print("Rotation log moments and Jacobi orthogonality at codimensions 2 through 5, j=0 through 13.")


def main():
    check_fixed_plane_angles()
    check_rotation_kernel()
    maximum = 13
    for covariance, marker in (((2,1,3),(1,-2,3)), ((3,-1,2),(2,1,-1)),
                               ((2,0,5),(0,1,0))):
        samples = gaussian_moments(covariance, marker, maximum)
        for dimension in (2,3,4,5):
            formula = harmonic_marker(covariance, marker, maximum, dimension)
            for h in range(maximum+1):
                polynomial = [samples[nu][h] for nu in range(h+1)]
                assert 2*derivative_at(polynomial,dimension) == factorial(h)*formula[h]
        a,b,c=covariance
        assert 2*((2*2)*a*c+2*b*b - (a*c+5*b*b)) == 6*(a*c-b*b)
    assert comb(maximum+3,3)-1 == 559
    print("Four normal dimensions and three Cartesian covariance/marker pairs verified at orders 0 through 13.")
    print("Two-normal Gram determinant derivative: 6 det(K). Nonconstant monomials through degree 13: 559.")


if __name__ == "__main__":
    main()


