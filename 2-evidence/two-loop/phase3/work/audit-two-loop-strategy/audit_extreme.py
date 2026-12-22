"""Independent Q-rank test of the extreme stationary row.

Take the quotient by the image of gamma wedge as a column space. This bypasses
the memo's trace projector, finite field rank estimates and normalization of
exterior multiplication. All pivots are exact fractions.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations

BASIS = range(11)
SPIN = range(32)
PAIR = list(combinations(BASIS, 2))
FORM = list(combinations(BASIS, 4))
PAIR_ID = {w: i for i, w in enumerate(PAIR)}
FORM_ID = {w: i for i, w in enumerate(FORM)}
LAM = {0: 1, 7: 1}


def sign(order):
    return (-1) ** sum(x > y for i, x in enumerate(order) for y in order[i + 1:])


def dual(i):
    return i if i == 10 else (i + 5) % 10


def gamma(i, spinor):
    out = {}
    for bits, value in spinor.items():
        if i == 10:
            out[bits] = value * (-1) ** bits.bit_count()
            continue
        b = 1 << (i % 5)
        if bool(bits & b) != (i >= 5):
            continue
        factor = 2 if i < 5 else 1
        out[bits ^ b] = factor * value * (-1) ** (bits & (b - 1)).bit_count()
    return out


def add_scaled(dst, src, factor):
    for k, value in src.items():
        value = dst.get(k, 0) + factor * value
        if value:
            dst[k] = value
        elif k in dst:
            del dst[k]
    return dst


class Basis:
    def __init__(self):
        self.rows = {}

    def clear(self, vector):
        v = vector.copy()
        for i in sorted(self.rows):
            if i in v:
                add_scaled(v, self.rows[i], -v[i])
        return v

    def insert(self, vector):
        v = self.clear(vector)
        if v:
            i = min(v)
            self.rows[i] = {j: Fraction(a, v[i]) for j, a in v.items()}


def trace_image(d, b):
    image = {}
    for c in BASIS:
        if c == d:
            continue
        key = tuple(sorted((c, d)))
        for bits, v in gamma(dual(c), {b: 1}).items():
            image[32 * PAIR_ID[key] + bits] = v if c < d else -v
    return image


def ward(I):
    out = Counter()
    # Sum the signed ordered a,b in F^{abcd} gamma_a gamma_b.
    for a, b, c, d in permutations(I):
        if c > d:
            continue
        for bits, v in gamma(a, gamma(b, LAM)).items():
            out[32 * PAIR_ID[c, d] + bits] += sign((a, b, c, d)) * v
    return {k: v for k, v in out.items() if v}


def centre(I):
    return sum(1 for i in I if i in (3, 4)) - sum(1 for i in I if i in (8, 9))


def lower(I):
    out = Counter()
    for i, old in enumerate(I):
        for f, w in [(8, 0), (8, 5), (9, 1), (9, 6)]:
            for new, coefficient in [(f, int(old == dual(w))), (w, -int(old == dual(f)))]:
                J = I[:i] + (new,) + I[i + 1:]
                if coefficient and len(set(J)) == 4:
                    out[tuple(sorted(J))] += coefficient * sign(J)
    return out


def run():
    for a in BASIS:
        for b in BASIS:
            for bits in SPIN:
                col = gamma(a, gamma(b, {bits: 1}))
                add_scaled(col, gamma(b, gamma(a, {bits: 1})), 1)
                assert col == ({bits: 2} if dual(a) == b else {})
    annihilator = Basis()
    for i in BASIS:
        annihilator.insert(gamma(i, LAM))
    assert len(annihilator.rows) == 9 and gamma(8, LAM) == gamma(9, LAM) == {}
    # The Chevalley pairing takes top exterior degree. Every potentially paired
    # pair of monomials here has a repeated index or fails to fill the volume.
    assert all(not (x & y == 0 and x | y == 31)
               for i in BASIS for x in gamma(i, LAM) for y in LAM)

    trivial = Basis()
    for d in BASIS:
        for b in SPIN:
            trivial.insert(trace_image(d, b))
    assert len(trivial.rows) == 11 * 32
    results = []
    joint = Basis()
    for degree in range(-2, 3):
        current = Basis()
        domain = [I for I in FORM if centre(I) == degree]
        for I in domain:
            w = trivial.clear(ward(I))
            current.insert(w)
            if degree == 0:
                squared = Counter()
                for J, a in lower(I).items():
                    add_scaled(squared, lower(J), a)
                out = {1760 + FORM_ID[J]: v for J, v in squared.items() if v}
                joint.insert(w | out)
        results.append([degree, len(domain), len(current.rows), len(domain) - len(current.rows)])
    assert [r[-1] for r in results] == [14, 14, 1, 0, 0]
    assert len(joint.rows) == results[2][1] == 120
    return {"field": "Q", "gamma_wedge_rank": len(trivial.rows), "rows_weight_dimension_rank_kernel": results,
            "weight_zero_rank_with_N_squared": len(joint.rows), "Clifford_annihilator_dimension": 2}


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=2))
