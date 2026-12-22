"""Check the shape mean directly on a rectangular target and two radial scales."""
from math import cos, exp, log, pi, prod, sqrt

EULER = 0.5772156649015328606


def gauss_legendre(order):
    result = []
    for i in range(1, order + 1):
        root = cos(pi * (i - 0.25) / (order + 0.5))
        for _ in range(10):
            previous, current = 1.0, root
            for j in range(2, order + 1):
                previous, current = current, (
                    (2*j - 1)*root*current - (j - 1)*previous
                ) / j
            derivative = order * (root * current - previous) / (root * root - 1)
            correction = current / derivative
            root -= correction
            if abs(correction) < 2e-16:
                break
        result.append((root, 2 / ((1 - root*root) * derivative**2)))
    return result


def binary_theta(x, y, scale):
    # Poisson-resum the first coordinate for uniform convergence in the cusp.
    prefactor = sqrt(y / scale)
    result = 0.0
    for first in range(-5, 6):
        for second in range(-5, 6):
            action = pi*y*(first*first/scale + scale*second*second)
            result += exp(-action) * cos(2*pi*x*first*second)
    return prefactor * result


def mean_numeric(scale, diagonal):
    rule = gauss_legendre(30)
    cutoff = 18.0
    area = sqrt(prod(diagonal))
    accumulator = 0.0
    for horizontal, first_weight in rule:
        x = horizontal / 2
        lower = sqrt(1 - x*x)
        for vertical, second_weight in rule:
            y = (lower + cutoff + (cutoff - lower)*vertical)/2
            theta = prod(binary_theta(x, y, scale*entry) for entry in diagonal)
            accumulator += first_weight*second_weight*(cutoff-lower)*theta/(4*y*y)
    return accumulator - log(cutoff)/(scale*area)


def eta_on_axis(y):
    return exp(-pi*y/12) * prod(1-exp(-2*pi*n*y) for n in range(1, 45))


def mean_formula(scale, diagonal):
    area = sqrt(prod(diagonal))
    target = area * scale
    shape = area / diagonal[0]
    return -log(4*pi*exp(-EULER)*target*shape
                * (eta_on_axis(target)*eta_on_axis(shape))**4) / target


if __name__ == "__main__":
    for t, diagonal in [(1.2, (0.8, 1.25)), (0.87, (1.1, 1.4))]:
        measured = mean_numeric(t, diagonal)
        predicted = mean_formula(t, diagonal)
        print(f"t={t}, G={diagonal}, modular integral={measured:.12f}, "
              f"orbit formula={predicted:.12f}, difference={measured-predicted:.2e}")
        assert abs(measured-predicted) < 8e-10

