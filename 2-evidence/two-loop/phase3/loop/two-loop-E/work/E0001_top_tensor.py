"""Evaluate the literal unprojected polynomial tensor in CK (2.24).

The spinor slots, the four-gamma bilinears, and all 7x7 determinants are exact.
The epsilon sum takes increasing seven- and four-index subsets, so the
unnormalized sum over permutations has an additional factor 7!4!.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E0001_cubic import (AXES, PAIRS, bivector, determinant, gamma, laplace_sign,
                         lower_bivector, nine_slots, pairing, spinor)


def orth_gamma(i, v):
    if i == 10:
        return gamma(i, v)
    a, b = gamma(i % 5, v), gamma(i % 5 + 5, v)
    sign = 1 if i < 5 else -1
    return [x + sign*y for x, y in zip(a, b)]


def top_read(z, slots, flipped_four=None):
    # In a diagonal frame all four different gammas already anticommute.
    ell = [[pairing(z, orth_gamma(a, v)) for v in slots] for a in AXES]
    value = 0
    summands = {}
    for four in combinations(AXES, 4):
        seven = [a for a in AXES if a not in four]
        orient = (-1) ** sum(a > b for a in seven for b in four)
        images = []
        for v in slots:
            for a in reversed(four):
                v = orth_gamma(a, v)
            images.append(v)
        subtotal = 0
        for i, j in combinations(range(9), 2):
            twoform = pairing(slots[i], images[j]) - pairing(slots[j], images[i])
            if twoform:
                rows = [[ell[a][s] for s in range(9) if s not in (i, j)] for a in seven]
                subtotal += laplace_sign(i, j) * determinant(rows) * twoform
        summands[four] = orient * subtotal
        value += orient * subtotal
    if flipped_four is None:
        flipped_four = max(summands, key=lambda s: abs(summands[s]))
    # det of gamma^orth = (create+annihilate,create-annihilate,parity)
    # relative to the original Witt frame is (-2)^5.
    return (Fraction(value, -32), Fraction(value-2*summands[flipped_four], -32),
            flipped_four, sum(x != 0 for x in summands.values()))


def read(z, b):
    slots = nine_slots(b)
    m = lower_bivector(bivector(z))
    a, c = next((i, j) for i, j in PAIRS if m[i][j])
    ell = [[pairing(z, gamma(i, v)) for v in slots] for i in AXES if i not in (a, c)]
    top = Fraction(laplace_sign(a, c)*determinant(ell), m[a][c])
    ck_top, wrong, four, terms = top_read(z, slots)
    assert top and ck_top and wrong != ck_top
    return dict(h=str(top), top_CK_224=str(ck_top), top_over_h=str(ck_top/top),
                nonzero_four_index_blocks=terms, flipped_block=four,
                wrong_top_over_h=str(wrong/top))


def closure_check():
    """Compare iota_lambda of the raw CK tensor by two contraction orders."""
    from E0001_cubic import unit, wedge
    z = spinor(0, 7, 1)
    basis = [unit(i) for i in range(32)]
    linear = [[pairing(z, orth_gamma(a, v)) for v in basis] for a in AXES]
    tensor = {}
    for four in combinations(AXES, 4):
        seven = [a for a in AXES if a not in four]
        sign = (-1) ** sum(a > b for a in seven for b in four)
        body = {(): 1}
        for a in seven:
            body = wedge(body, {(i,): x for i, x in enumerate(linear[a]) if x})
        contraction = {}
        for i, v in enumerate(basis):
            for a in reversed(four):
                v = orth_gamma(a, v)
            x = 2*pairing(z, v)
            if x:
                contraction[(i,)] = x
        # q annihilates each linear factor. Passing seven factors contributes -1.
        for key, x in wedge(body, contraction).items():
            tensor[key] = tensor.get(key, 0) - sign*x
    actual = {k: Fraction(x, -32) for k, x in tensor.items() if x}
    key = tuple(range(24, 32))
    assert actual == {key: 1}
    direct = top_read(z, [z] + [basis[j] for j in key])[0]
    assert direct == actual[key]
    # The nine-L minor used in Berkovits (4.21) is closed: one of its
    # columns becomes (lambda Gamma^a lambda), zero by the pure constraint.
    assert all(pairing(z, gamma(a, z)) == 0 for a in AXES)
    return dict(lambda_Fock=[0, 7], theta_Fock=list(key), nonzero_components=len(actual),
                raw_CK_224_contraction=str(direct), Berkovits_421_minor_contraction="0")


def main():
    changes = [(3, 4, 1), (1, 10, -1), (5, 8, 1), (0, 7, 1), (4, 10, 1),
               (2, 3, -1), (5, 9, 1), (1, 3, 1), (6, 10, -1), (0, 4, 1)]
    z0, z1 = spinor(0, 7, 1), spinor(0, 7, -2, changes)
    bar0 = spinor(31, 24, 1)
    bar1 = spinor(31, 24, 3, [(3, 10, 1), (1, 4, 1), (0, 2, -1), (5, 8, 1)])
    results = [read(z, b) for z, b in ((z0, bar0), (z1, bar0), (z1, bar1))]
    print(json.dumps({"CK_equation":"1212.5175v2 (2.24)", "frames":results, "closure":closure_check()}, indent=2))


if __name__ == "__main__":
    main()
