"""Berezin integral for the auxiliary doublet in the proof of ESW Theorem 4.4.

A single holomorphic momentum symbol and two independent Grassmann sources
probe the two affine sources of the odd auxiliary variables on the fiber.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from time import process_time
import json


def exterior_sign(left, right):
    if left & right:
        return 0
    inversions = sum((right & ((1 << i)-1)).bit_count()
                     for i in range(left.bit_length()) if left & (1 << i))
    return -1 if inversions % 2 else 1


def multiply_exponential(poly, first, second, coefficient):
    # Each factor is exp(t xi_i xi_j) = 1 + t xi_i xi_j.
    a, b = 1 << first, 1 << second
    pair = a | b
    factor = coefficient * exterior_sign(a, b)
    result = poly.copy()
    for mask, value in poly.items():
        sign = exterior_sign(mask, pair)
        if sign:
            combined = mask | pair
            result[combined] = result.get(combined, 0) + sign * value * factor
    return result


def integrate(k, t, h):
    n = len(k)
    poly = {0: F(1)}
    # Fiber ordering is rho[0:n], antifield[0:n]; sources theta, eta last.
    for i in range(n):
        poly = multiply_exponential(poly, i, n+i, -1/h)
        poly = multiply_exponential(poly, 2*n, n+i, k[i]/h)
        poly = multiply_exponential(poly, 2*n+1, i, t[i]/h)
    full = (1 << (2*n))-1
    off_diagonal = poly.get(full | (3 << (2*n)), 0) / poly[full]
    return poly[full], off_diagonal


def main():
    start = process_time()
    rows = []
    for k in ([1,2,-1,3,1], [2,0,3,-2,1]):
        # t_j rho_j is the component of B . (k wedge rho).
        t = [0]*5
        for m,(i,j) in enumerate(combinations(range(5),2), start=1):
            entry = (-1)**m * m
            t[j] += entry * k[i]
            t[i] -= entry * k[j]
        assert any(t) and sum(x*y for x,y in zip(k,t)) == 0
        for h in (F(1,2), F(2)):
            vacuum, mixed = integrate(k, t, h)
            null_vacuum, null_mixed = integrate([0]*5, [0]*5, h)
            assert mixed == null_mixed == 0 and vacuum == null_vacuum
            broken = list(t)
            broken[0] += 1
            _, control = integrate(k, broken, h)
            assert control == -k[0]/h
            rows.append(dict(k=k, hbar=str(h), full_fiber_coefficient=str(vacuum),
                             normalized_mixed_source=str(mixed),
                             broken_complex_mixed_source=str(control)))
    path = Path(__file__).resolve().with_name("sym-doublet.json")
    result = dict(test="finite symbol of 10D SYM auxiliary doublet",
                  rows=rows, cpu_seconds=process_time()-start)
    path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(path.name, rows, "CPU", result["cpu_seconds"])


if __name__ == "__main__":
    main()
