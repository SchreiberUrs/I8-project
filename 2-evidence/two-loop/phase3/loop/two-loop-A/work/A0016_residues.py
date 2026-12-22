"""Exact cone and normal-face controls for the 11D pure-spinor Ward test.

Checks angular Laurent selection, the two graded coordinate rings, radial
contact moments and the moment-map identity on strict spinor tangent vectors.
No supergravity amplitude or counterterm coefficient is evaluated.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, prod
import json
from A0016_geometry import BLADES, DIM, blade, pairing, rref, sum_scaled, unit


def character_b5(pairs, spin):
    """B5 Weyl dimension for pairs*omega_2 + spin*omega_5."""
    rho = [Q(9-2*i, 2) for i in range(5)]
    weight = [r + Q(spin, 2) + (pairs if i < 2 else 0) for i, r in enumerate(rho)]
    dimension = prod(a/b for a,b in zip(weight, rho))
    for i, j in combinations(range(5), 2):
        dimension *= (weight[i]**2-weight[j]**2)/(rho[i]**2-rho[j]**2)
    assert dimension.denominator == 1
    return int(dimension)


def plucker(k):
    if k < 0:
        return 0
    weight = (k, k, 0, 0, 0)
    dimension = prod(Q(weight[i]-weight[j]+j-i, j-i) for i,j in combinations(range(5), 2))
    assert dimension.denominator == 1
    return int(dimension)


def hilbert(numerator, dimension, degree):
    return sum(h*comb(degree-j+dimension-1, dimension-1) for j,h in enumerate(numerator) if j <= degree)


def ring_checks():
    # Alternating numerator of the 32-coordinate free resolution, Movshev (49).
    betti = [[(0,1)], [(2,11)], [(4,66)], [(5,32),(6,231)], [(7,352)],
             [(9,352)], [(10,231),(11,32)], [(12,66)], [(14,11)], [(16,1)]]
    h = [1,9,34,66,66,34,9,1]
    for j in range(17):
        free = sum((-1)**i*c for i,row in enumerate(betti) for k,c in row if k == j)
        factorized = sum(z*(-1)**(j-i)*comb(9,j-i) for i,z in enumerate(h) if 0 <= j-i <= 9)
        assert free == factorized
    for degree in range(30):
        assert sum(character_b5(j,degree-2*j) for j in range(degree//2+1)) == hilbert(h,23,degree)
        assert plucker(degree) == hilbert([1,3,1],7,degree)
    return dict(cone_dimension=23, cone_h_vector=h, cone_a_invariant=len(h)-1-23,
                normal_dimension=7, normal_h_vector=[1,3,1], normal_a_invariant=2-7,
                normal_degree=5, Weyl_character_tests=60,
                normal_dual_scalar_dimensions_for_m_4_through_12=[plucker(m-5) for m in range(4,13)])


def moment_map():
    z = sum_scaled(unit(0), unit(7), 1)
    tangent = [blade(i,j,z) for i,j in BLADES]
    assert len(rref(tangent,DIM)[1]) == 23
    checks = 0
    for i, X in enumerate(BLADES):
        for j, Y in enumerate(BLADES):
            XYz = blade(*X,tangent[j])
            YXz = blade(*Y,tangent[i])
            assert 2*pairing(tangent[i],tangent[j]) == -pairing(z,sum_scaled(XYz,YXz,-1))
            checks += 1
    # Along this normal-line chart B=s B0. u=C(z,dz) and du on spin orbit
    # tangents both scale as s. The full barred T coefficient scales as s^3.
    u = [pairing(z, t) for t in tangent]
    c = [[pairing(a,b) for b in tangent] for a in tangent]
    for scale in (-2,0,3,7):
        v = sum_scaled(unit(0),unit(7),scale)
        tt = [blade(i,j,v) for i,j in BLADES]
        assert [pairing(v,t) for t in tt] == [scale*x for x in u]
        assert all(pairing(a,b) == scale*c[i][j] for i,a in enumerate(tt) for j,b in enumerate(tt))
    return dict(smooth_affine_spin_orbit_rank=23, bracket_checks=checks,
                transverse_scales=[-2,0,3,7], full_barred_T_normal_order=3)


def radial():
    # With one external component ghost removed the primitive has pure ghost 6.
    # For an unregulated term of intrinsic r-degree k the angularly separated
    # tip shell scales as delta^(22-k), where delta is a cutoff on xi=rho^2.
    exponents = {}
    for k in range(23):
        hol, bar = 6-k, -k
        rho_power = 46 - 7 + hol + bar - 1
        assert rho_power == 2*(22-k)
        exponents[k] = rho_power//2
    assert min(exponents[k] for k in range(16)) == 7
    # Normalized top-cohomology insertion. Its radial integrals are exact
    # gamma integrals after saturation of 23 r's from the smooth regulator.
    moments = {}
    for scale in (1,2,7,31):
        row = [Q(scale**23*factorial(22+j),factorial(22)*scale**(23+j)) for j in range(6)]
        assert row[0] == 1
        assert all(row[j] == Q(prod(range(23,23+j)),scale**j) for j in range(1,6))
        moments[scale] = list(map(str,row))
    return dict(cutoff="xi=rho^2", cutoff_powers_by_r_degree=exponents,
                worst_horizontal_word_tip_exponent=7,
                critical_primitive_r_degree=22, critical_pre_top_bidegree=[-16,-22],
                normalized_radial_moments=moments)


def exceptional():
    # Circle integral of t^(4-m) t^a conjugate(t)^b dt. Only degree -1
    # survives angular integration. The remaining radius factor is rho^(2b).
    checks = 0
    for m in range(1,38):
        for a in range(36):
            for b in range(9):
                zero_mode = 4-m+a-b == -1
                power = 5-m+a+b
                if zero_mode:
                    assert power == 2*b
                contributes = zero_mode and power == 0
                assert contributes == (b == 0 and a == m-5)
                checks += 1
    # Gr(2,5) graph chart. Its first order Plucker coordinates
    # in the pivot-open pair 12 supply all six vertical cotangent directions.
    cols = [(i,j) for i in range(2) for j in range(2,5)]
    rows = []
    for i,j in combinations(range(5),2):
        row = []
        for leg,k in cols:
            a,b = ((k,1) if leg == 0 else (0,k))
            row.append(int((a,b)==(i,j))-int((b,a)==(i,j)))
        rows.append(row)
    assert len(rref(rows,6)[1]) == 6
    # Cubic and quartic two-loop skeletons with holomorphic external fields.
    # This bound presumes the covariant N basis and no independent smoothing.
    raw_bounds = {}
    for n in (4,7,8,10,11):
        rows = []
        for quartic in range((n+2)//2+1):
            cubic = n+2-2*quartic
            vertices = cubic+quartic
            edges = vertices+1
            assert 3*cubic+4*quartic == 2*edges+n
            m = 4*edges+6*vertices+3*quartic-vertices
            assert m == 9*n+22-6*quartic
            rows.append(m)
        raw_bounds[n] = max(rows)
    return dict(discrepancy=4, minimum_meromorphic_pole=5, normal_fiber_dimension=6,
                normal_Plucker_rank=6, Laurent_tests=checks,
                raw_two_loop_pole_bound=raw_bounds,
                raw_normal_jet_bound_at_eleven_superfields=raw_bounds[11]-5)


if __name__ == "__main__":
    print(json.dumps(dict(rings=ring_checks(), moment_map=moment_map(), apex=radial(),
                          exceptional=exceptional()),indent=2))

