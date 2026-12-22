"""Exact checks for the nonzero SUSY-ghost ray. Run with python3 -IB."""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_pairing import Gaussian, ONE, ZERO, II, power, wedge


def rational(x):
    return ONE.scale(F(x))


def ratio(a, b):
    return a * power(b, -1)


def sign(order):
    return (-1)**sum(a > b for i, a in enumerate(order) for b in order[i+1:])


def strip_volume(lam):
    # The component pure-spinor bracket is one quarter of the spin-top
    # coefficient. Gamma_t is parity and Gamma_f is exterior creation.
    r_squared = power(lam, 2).scale(-2)
    blades = [(31, 1)] + [(31 ^ (1 << j), (-1)**j) for j in range(5)]
    rows = []
    for mask, coef in blades:
        columns = []
        for j in range(5):
            creation = (-1)**(mask & ((1 << j)-1)).bit_count()
            columns.append(coef*creation if mask == 31 ^ (1 << j) else 0)
        columns.append(-coef if mask == 31 else 0)
        rows.append([r_squared.scale(F(x, 4)) for x in columns])
    half_speed = power(lam, 2).scale(F(1, 2))
    assert rows[0][5] == half_speed
    assert all(rows[j+1][j] == half_speed.scale(-1) for j in range(5))
    det = ZERO
    for order in permutations(range(6)):
        term = rational(sign(order))
        for j, col in enumerate(order):
            term *= rows[j][col]
        det += term
    return det.scale((-1)**15)


def endpoints(lam, moving_odd_top):
    # psi and the moving SUSY ghost are written in fixed units of r0.
    r_squared = power(lam, 2).scale(-2)
    odd_top = lam if moving_odd_top else ONE
    for p in (-1, 1):
        # Solve the closure equations with unit bottom ghost on each leg.
        three_form = ratio(rational(-16*p), r_squared)
        susy_over_r0 = (lam * three_form).scale(F(1, 4))
        assert (lam * susy_over_r0).scale(-F(1, 2)) + rational(p) == ZERO
        psi_over_r0 = ratio(rational(2*p), lam)
        assert (lam * psi_over_r0).scale(-F(1, 2)) + rational(p) == ZERO
        gamma_read = three_form.scale(-p)
        mu_read = (odd_top * psi_over_r0).scale(-F(2, p))
        mu = power(mu_read, -1)
        gamma = power(gamma_read, -1)
        assert gamma == r_squared.scale(F(1, 16))
        assert mu == ratio(lam, odd_top).scale(-F(1, 4))
    return mu, gamma


def weights():
    # Bottom vector and reducibility ghosts have degrees 1 and 2.
    # The kinetic derivative supplies one of the six spectator directions.
    def vertex(n_mu, n_gamma, derivative=0):
        return 6-derivative-n_mu-2*n_gamma

    W, G, U, K = (vertex(1, 1, 1), vertex(2, 1), vertex(0, 3), vertex(4, 1))
    assert (W, G, U, K) == (2, 2, 0, 0)
    assert 6-1-2-1 == W  # Independent symplectic read (degree -1).
    assert 3*G+U-6*W == 3*(K+2*W-3*G) == -6
    assert 7*G+5*U-13*W == 3*K+4*U-5*G-W == -12
    # Component packets. A physical boson on a k-mask has weight k-g0.
    assert (1-1)+(4-2)+(1-1) == G  # Einstein, opposite shear
    assert 3*(2-2) == U
    assert 4*(1-1)+(2-2) == K


def ledgers(lam, moving_odd_top):
    s_mu, s_gamma = endpoints(lam, moving_odd_top)
    a, b = s_mu.scale(-4), s_gamma.scale(-8)
    x = power(lam, 2)
    r_squared = x.scale(-2)
    midpoint = r_squared.scale(F(1, 8))
    W = midpoint*s_mu*s_gamma
    assert W == (x*a*b).scale(-F(1, 128))
    # Ratios of the trace coefficients to their reference values.
    W, G = x*a*b, x*power(a, 2)*b
    U, K = power(b, 3), power(a, 4)*b
    seed = K*power(W, 2)*power(G, -3)
    eff2 = power(G, 3)*U*power(W, -6)
    tree = power(K, 3)*power(U, 4)*power(G, -5)*power(W, -1)
    loop = power(G, 7)*power(U, 5)*power(W, -13)
    assert seed == power(lam, -2) and power(seed, 3) == eff2 == power(lam, -6)
    assert tree == loop == power(lam, -12)*a*power(b, 9)
    vr = strip_volume(lam).scale(-64)
    assert vr == power(lam, 12)
    Ws, Gs, Us, Ks = [ratio(z, vr) for z in (W, G, U, K)]
    hs = power(vr, -1)  # hbar_Gate / hbar_Gate,0 at fixed physical hbar
    assert Ks*power(Ws, 2)*power(Gs, -3) == seed
    assert power(hs, 2)*power(Gs, 3)*Us*power(Ws, -6) == eff2
    assert power(Gs, 3)*Us*power(Ws, -6) == eff2*power(vr, 2)


def density():
    # Explicit exterior Jacobian in z=x+iy; ds is last on the real side.
    z = [{1 << (2*j):ONE, 1 << (2*j+1):II} for j in range(5)]
    bar = [{1 << (2*j):ONE, 1 << (2*j+1):II.scale(-1)} for j in range(5)]
    dt = {1 << 10:ONE}
    assert wedge(z[0], bar[0])[3] == II.scale(-2)
    q10 = wedge(*bar, *z)[1023]
    assert q10 == power(II.scale(2), 5)
    q = wedge(*bar, dt, *z)[2047]
    assert q == q10.scale(-1) and q.scale(F(1, 32)) == II.scale(-1)
    # In one plane the integral of the Gaussian is 2*pi*t in dx dy.
    # Cancel pi*t symbolically and use the oriented holomorphic kernel.
    assert rational(2)*II.scale(2)*power(II.scale(4), -1) == ONE
    for edges, vertices in [(1, 2), (3, 2), (13, 12)]:
        cycles = edges-vertices+1
        for jac in (q10, q, II.scale(-1)):
            hol_over_real = power(jac, vertices-1)*power(jac, -edges)
            assert hol_over_real == power(jac, -cycles)
            real_graph = power(jac, vertices)*power(jac, -edges)
            # Couplings multiply by jac when a fixed action is written in
            # real density. The real normalized trace is jac^cycles times
            # the old trace; the final local density gets just one jac.
            assert real_graph*power(hol_over_real, -1) == jac


def reference_target():
    # Signed four-creator chart, with common hbar_phys^2*kappa^4/pi^10 removed.
    v = -F(1, 64)
    W, G, U, K = [v*y for y in (F(1, 2), -F(1, 8), -F(1, 8), F(1, 2))]
    alpha3 = F(4, 2**10*384**3)
    classical = K**3*U**4/(G**5*W)*alpha3
    joint_trace = F(1, 2**10*243)
    physical_trace = -joint_trace
    loop = 4*physical_trace*(-G)**7*U**5/W**13
    return -classical/loop


if __name__ == "__main__":
    if (Path(__file__).resolve().parent / "inbox/STOP").exists():
        raise SystemExit("STOP")
    weights()
    for lam in (ONE, rational(-1), rational(2), rational(F(1, 3)), II,
                Gaussian(F(1), F(2))):
        for moving in (False, True):
            ledgers(lam, moving)
    density()
    print("Checked BV weights and packet degrees; six exact complex scales,")
    print("two odd-top conventions, six translations and the signed determinant.")
    print("Checked the exterior Jacobian, tree and two-loop density changes.")
    print("Conditional physical target from the signed input couplings:", reference_target())
