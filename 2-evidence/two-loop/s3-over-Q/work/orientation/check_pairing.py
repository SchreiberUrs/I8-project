"""Check the two Wick-rotated bosonic packets using only exact Gaussian rationals."""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import permutations, product


@dataclass(frozen=True)
class Gaussian:
    re: F = F(0)
    im: F = F(0)

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __mul__(self, other):
        return Gaussian(self.re*other.re-self.im*other.im, self.re*other.im+self.im*other.re)

    def scale(self, n):
        return Gaussian(self.re*n, self.im*n)

    def __str__(self):
        return f"({self.re}, {self.im}i)"


ZERO, ONE, II = Gaussian(), Gaussian(F(1)), Gaussian(F(0), F(1))
TOP = (1 << 11)-1


def add_form(a, b, sign=1):
    c = dict(a)
    for mask, value in b.items():
        c[mask] = c.get(mask, ZERO) + value.scale(sign)
    return {mask: v for mask, v in c.items() if v != ZERO}


def wedge(*forms):
    out = {0: ONE}
    for form in forms:
        c = {}
        for p, x in out.items():
            for q, y in form.items():
                if p & q:
                    continue
                inversions = sum((q % (1 << k)).bit_count() for k in range(11) if p & (1 << k))
                key = p | q
                c[key] = c.get(key, ZERO) + (x*y).scale((-1)**inversions)
        out = {mask: v for mask, v in c.items() if v != ZERO}
    return out


def cubic(C, p):
    terms = []
    for i,j,k in permutations(range(3)):
        terms.append(wedge(C[i], p[j], C[j], p[k], C[k]).get(TOP, ZERO))
    return sum(terms, ZERO).scale(F(1, 6))


def metric_pair(a, b, lorentz):
    total = ZERO
    for k in range(11):
        inverse = F(1, 2) if k < 10 else (-1 if lorentz else 1)
        total += (a.get(1 << k, ZERO)*b.get(1 << k, ZERO)).scale(inverse)
    return total


def trace_word(word, h, x, lorentz):
    # R_i has endomorphism h_i^sharp (x_i . -) - x_i^sharp (h_i . -).
    total = ZERO
    for choices in product(range(2), repeat=len(word)):
        factors = [(x[i], h[i]) if swap else (h[i], x[i]) for i, swap in zip(word, choices)]
        term = ONE.scale((-1)**sum(choices))
        for a, b in zip(factors, factors[1:]+factors[:1]):
            term *= metric_pair(a[1], b[0], lorentz)
            if term == ZERO:
                break
        total += term
    return total


def characteristic(z, bar, dt, perm, lorentz):
    h, x = z[:4], [bar[i] for i in perm]
    forms = [wedge(k, a) for k, a in zip(h, x)]
    volume = wedge(z[4], bar[4], dt, *forms).get(TOP, ZERO)
    fourth, square = ZERO, ZERO
    for word in permutations(range(4)):
        fourth += trace_word(word, h, x, lorentz)
        square += trace_word(word[:2], h, x, lorentz)*trace_word(word[2:], h, x, lorentz)
    return volume*fourth, volume*square.scale(F(-1, 4))


def run_slice(lorentz):
    # g_E=2*sum(dx^2+dy^2)+ds^2, g_L=2*sum(dx^2+dy^2)-dT^2.
    # z=x+i*y has inverse metric (dz,dbar)=1; ds=i*dT on the Lorentzian slice.
    z = [{1 << (2*k): ONE, 1 << (2*k+1): II} for k in range(5)]
    bar = [{1 << (2*k): ONE, 1 << (2*k+1): II.scale(-1)} for k in range(5)]
    dt = {1 << 10: II if lorentz else ONE}
    tau = wedge(*bar, dt, *z)[TOP]
    assert tau == (ONE if lorentz else II.scale(-1)).scale(32)
    assert metric_pair(dt, dt, lorentz) == ONE
    for k in range(5):
        for j in range(5):
            assert metric_pair(z[k], z[j], lorentz) == ZERO
            assert metric_pair(z[k], bar[j], lorentz) == (ONE if j == k else ZERO)
    C = [wedge(z[2], bar[1], bar[3]), wedge(z[3], bar[0], bar[2]), wedge(z[4], bar[4], dt)]
    p = [z[0], z[1], add_form({}, add_form(z[0], z[1]), -1)]
    U = cubic(C, p)
    assert U == tau
    assert cubic([wedge(p[0], bar[1], bar[3]), *C[1:]], p) == ZERO
    label = "Lorentz" if lorentz else "Euclidean"
    print(label, "trace", tau, "cubic geometric", U, "physical exponent", II*U)
    for perm, terms in [((1, 0, 3, 2), (0, -8)), ((1, 2, 3, 0), (-8, 0))]:
        pieces = characteristic(z, bar, dt, perm, lorentz)
        assert pieces == tuple(tau.scale(s) for s in terms)
        K5 = pieces[0] + pieces[1]
        assert II*K5 == (II*tau).scale(-8)
        print(label, "quintic", perm, "fourth and paired trace", *pieces, "physical exponent", II*K5)


def power(z, n):
    if n < 0:
        norm = z.re*z.re+z.im*z.im
        z = Gaussian(z.re/norm, -z.im/norm)
        n = -n
    value = ONE
    for _ in range(n):
        value *= z
    return value


def target_factor(W, G, U, K, hbar=ONE):
    return power(W, 12)*power(G, -12)*power(K, 3)*power(U, -1)*power(hbar, -2)


def controls():
    minus = ONE.scale(-1)
    assert target_factor(II, ONE, ONE, ONE) == ONE
    assert target_factor(II, II, II, II) == minus
    assert target_factor(ONE, ONE, II, II) == minus
    assert target_factor(ONE, ONE, ONE, ONE, II.scale(-1)) == minus
    assert target_factor(II, II, II, II, II) == ONE
    for a, b in [(II, ONE), (Gaussian(F(2), F(3)), Gaussian(F(-1), F(2)))]:
        assert target_factor(a*b, power(a, 2)*b, power(b, 3), power(a, 4)*b) == ONE
    density = II.scale(-1)
    for edges, vertices, expected in ((1, 2, ONE), (3, 2, minus), (13, 12, minus)):
        assert power(density, vertices-1)*power(density, -edges) == expected
    c0, loop0 = F(-1, 55296), F(-1, 972)
    physical_loop = -loop0
    assert -c0/physical_loop == F(9, 512) and c0 + F(9, 512)*physical_loop == 0
    print("target phase: W alone +1, physical common i -1, field rephasing +1")
    print("tree vs two-loop density: +1, -1; conditional target", -c0/physical_loop)


if __name__ == "__main__":
    run_slice(False)
    run_slice(True)
    controls()
    print("All exact pairing-phase checks passed.")
