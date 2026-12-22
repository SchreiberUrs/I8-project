"""Exact cutoff and endpoint controls. These are test symbols, not CK amplitudes."""
from fractions import Fraction as F
from math import comb, prod
import json


def radial_series(dimension, denominator_power, terms):
    # int_B d_i[p_j/(p^2+m^2)^a], divided by area(S^(d-1)) and with m=1.
    # Rotational invariance fixes the flux of n_i n_j to delta_ij / d.
    return {dimension - 2 * denominator_power - 2 * n:
            F((-1)**n * comb(denominator_power + n - 1, n), dimension)
            for n in range(terms)}


def angular_moment(dimension, pairs):
    # Normalized sphere average of n_1^(2*pairs).
    return F(prod(range(1, 2*pairs, 2)), prod(dimension+2*k for k in range(pairs)))


def cyclic_trace():
    modes = list(range(-3, 4))
    after = lambda n: modes[(modes.index(n)+1) % len(modes)]
    # A|n> = |n+1>, B|n> = n|n-1>. Diagonal of AB-BA.
    commutator = {n: n-after(n) for n in modes}
    return [sum(commutator.values()), sum(commutator[n] for n in (-1, 0, 1))]


def main():
    regulator = lambda p: int(abs(p) < 1)
    u = F(3, 4)
    product, output = regulator(u)**2, regulator(2*u)
    assert (product, output) == (1, 0)
    # For Q(p) with its single nonzero off-diagonal entry p, [Q(p),K(p)] = 0.
    assert all(regulator(p)*p - p*regulator(p) == 0 for p in [u, 2*u, 0, -u])
    traces = cyclic_trace()
    assert traces == [0, -3]
    records = {}
    for d, a in [(11, 5), (11, 6), (22, 11)]:
        series = radial_series(d, a, 4)
        assert series[d-2*a] == angular_moment(d, 1)
        records[f"d{d}_a{a}"] = {str(k): str(v) for k, v in series.items()}
    assert 0 not in radial_series(11, 5, 4) and radial_series(22, 11, 4)[0] == F(1, 22)
    # Differentiating/contracting a heat edge on [a,b] gives K_a-K_b.
    # At p^2=0 the regulated propagator is b-a and its contraction has no pole.
    # Independent massive identity is checked exactly with a nonzero IR remainder.
    p2, mass2 = F(5, 3), F(4, 9)
    inverse, remainder = p2/(p2+mass2), mass2/(p2+mass2)
    assert inverse + remainder == 1
    # Taking the simple Laurent residue in each of five independent denominators:
    # contracting line e kills the maximal residue even with analytic numerator.
    wanted = (-1,)*5
    cut_signatures = [tuple(0 if j == i else -1 for j in range(5)) for i in range(5)]
    assert wanted not in cut_signatures
    print(json.dumps(dict(projected_product=[product,output], traces_all_and_cut=traces,
          shell_delta_over_unit_sphere=records, mass_remainder=str(remainder),
          contracted_five_residues=[int(x == wanted) for x in cut_signatures]), indent=2))


if __name__ == "__main__":
    main()
