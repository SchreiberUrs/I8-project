"""Exact polynomial checks of the free ordinary-source comparison in ten dimensions.

Work with universal Clifford words, with no momentum assignment or spinor
sample. Euclidean generators square to one; polynomial identities complexify.
RR uses the exterior derivative and interior product on every form degree.
The mixed Euler map uses the fully antisymmetric three-gamma directly.
"""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
import json

D = 10
AXES = range(D)
PAIRS = list(combinations_with_replacement(AXES, 2))


@cache
def reduce_word(word):
    inversions = sum(a > b for i, a in enumerate(word) for b in word[i + 1:])
    return tuple(sorted(a for a, n in Counter(word).items() if n % 2)), (-1)**inversions


def add(out, word, coeff):
    if coeff:
        key, sign = reduce_word(word)
        out[key] = out.get(key, 0) + sign*coeff
        if not out[key]:
            del out[key]


def orientations(i, j):
    return [(i, j), (j, i)] if i != j else [(i, i)]


def rr():
    count = 0
    for k in range(D + 1):
        for form in combinations(AXES, k):
            for i, j in PAIRS:
                left, right = {}, {}
                if i == j:
                    add(right, form, (-1)**k)
                for a, b in orientations(i, j):
                    add(left, (a,) + form + (b,), 1)
                    if b in form:
                        ix = form.index(b)
                        rest = form[:ix] + form[ix + 1:]
                        if a not in rest:
                            # add normalizes the exterior insertion as a Clifford
                            # product only after excluding its contraction part.
                            add(right, (a,) + rest, -2*(-1)**(k + ix))
                assert left == right, (form, i, j)
                count += 1
    return count


def mixed():
    linear, quadratic = 0, 0
    for field in range(D + 1):
        chi = field == D
        lam, lam_sign = ((), -1) if chi else ((field,), 1)
        for j in AXES:
            # Coefficient of p_j on an arbitrary spinor in one input field.
            e_chi = {}
            add(e_chi, (j,), int(chi))
            add(e_chi, (), -int(field == j))
            dilatino = {word: -(D - 2)*q for word, q in e_chi.items()}
            for mu in AXES:
                vec = {}
                add(vec, (j,), int(mu == field))
                add(vec, (), -int(mu == j and chi))
                for word, q in e_chi.items():
                    add(vec, (mu,) + word, q)
                rarita = {}
                for rho in AXES:
                    if len({mu, j, rho}) != 3:
                        continue
                    three = (mu, j, rho)
                    add(rarita, three, (D - 2)*int(rho == field))
                    add(rarita, three + (rho,) + lam, -lam_sign)
                assert rarita == {key: (D - 2)*val for key, val in vec.items()}
                for word, q in vec.items():
                    add(dilatino, (mu,) + word, q)
                linear += 1
            expected = {}
            add(expected, (j,) + lam, -lam_sign)
            assert dilatino == expected
            linear += 1

        for i, j in PAIRS:
            # p.E + slash(p) E_chi = 0 on each independent original input.
            identity = {}
            for a, b in orientations(i, j):
                if a == field:
                    add(identity, (b,), 1)
                if chi and a == b:
                    add(identity, (), -1)
                if chi:
                    add(identity, (a, b), 1)
                if b == field:
                    add(identity, (a,), -1)
            assert not identity
            quadratic += 1

    # Evaluate both Euler operators on the gauge image, as quadratic polynomials.
    for i, j in PAIRS:
        for mu in AXES:
            vec = {}
            for a, b in orientations(i, j):
                if b == mu:
                    add(vec, (a,), 1)
                if a == mu:
                    add(vec, (b,), -1)
            assert not vec
            quadratic += 1
        spin = {}
        for a, b in orientations(i, j):
            add(spin, (a, b), 1)
            add(spin, (), -int(a == b))
        assert not spin
        quadratic += 1
    return linear, quadratic


def run():
    rr_count = rr()
    linear, quadratic = mixed()
    assert rr_count == (1 << D)*55
    return {"dimension": D, "RR_quadratic_coefficients_all_even_and_odd_degrees": rr_count,
            "mixed_Euler_linear_coefficients": linear,
            "mixed_Noether_and_gauge_quadratic_coefficients": quadratic,
            "dilatino_denominator": D-2}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
