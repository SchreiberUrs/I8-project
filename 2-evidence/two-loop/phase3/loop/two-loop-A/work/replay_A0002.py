"""Counting bounds and arity checks for INSTR-A-0002. Python 3.11+, -B."""
from collections import Counter
from fractions import Fraction as F
from hashlib import file_digest, sha256
from io import BytesIO
from itertools import combinations_with_replacement, permutations, product
import json
from math import comb, factorial, prod
from pathlib import Path
from zipfile import ZipFile

WORK = Path(__file__).resolve().parent
PUBLIC = WORK.parents[3] / 'I8'
MAX = 12  # One dummy external label marks the Slavnov insertion.
ONE = [1] + [0] * MAX
SET = [1] * (MAX + 1)  # EGF coefficients in the x^n/n! basis.


def mul(a, b):
    return [sum(comb(n, i) * a[i] * b[n-i] for i in range(n+1)) for n in range(MAX+1)]


def power(a, k):
    result = ONE
    for _ in range(k):
        result = mul(result, a)
    return result


def envelope():
    chains = ONE.copy()
    for n in range(1, MAX+1):
        chains[n] = sum(comb(n, i) * chains[n-i] for i in range(1, n+1))
    roots = mul(SET, SET)
    theta = [0] * (MAX+1)
    for fixed, multiplicity in [(3, 1), (1, 3), (0, 2)]:
        ordered = mul(roots, power(chains, fixed))
        reversed_endpoints = power(SET, fixed)
        for n in range(MAX+1):
            theta[n] += multiplicity * (ordered[n] + reversed_endpoints[n])
    loop_choices = [x+y for x, y in zip(chains, SET)]
    # No empty loops: each ordered sequence and its reversal-fixed
    # alternative lose one empty case. Then loop-swapping has zero fixed objects.
    nonempty = loop_choices.copy()
    nonempty[0] -= 2
    bouquet_nonempty = mul(SET, mul(nonempty, nonempty))
    bouquet = [v+4 for v in mul(SET, mul(loop_choices, loop_choices))]
    assert all(x % 12 == 0 for x in theta)
    assert all(x % 8 == 0 for x in bouquet + bouquet_nonempty)
    return {n: dict(theta=theta[n]//12, bouquet=bouquet[n]//8,
                    bouquet_no_bare_tadpole=bouquet_nonempty[n]//8,
                    all=(theta[n]//12 + bouquet[n]//8))
            for n in range(1, MAX+1)}


# H=graviton, C=three-form, P=gravitino. Only physical-species cubic rules.
COLORS = range(3)
VERTICES = {tuple(sorted(q)) for q in ((0,0,0), (0,1,1), (0,2,2), (1,1,1), (1,2,2))}
ENDS = [t for t in product(COLORS, repeat=3) if tuple(sorted(t)) in VERTICES]


def powers(ext):
    transfer = [[sum(tuple(sorted((a,b,x))) in VERTICES for x in ext) for b in COLORS]
                for a in COLORS]
    matrices = [[[int(a == b) for b in COLORS] for a in COLORS]]
    for _ in range(MAX):
        matrices.append([[sum(matrices[-1][a][c] * transfer[c][b] for c in COLORS)
                          for b in COLORS] for a in COLORS])
    return matrices


def cubic_sector(n):
    # A labelled external singleton at every interior vertex of a theta path.
    # No trivalent bouquet can have a degree-four junction.
    answer = Counter()
    for lens in combinations_with_replacement(range(n+1), 3):
        if sum(lens) != n:
            continue
        autos = [p for p in permutations(range(3)) if tuple(lens[j] for j in p) == lens]
        fixed = Counter()
        for p in autos:
            if any(p[i] != i and lens[i] for i in range(3)):
                continue  # A label would be carried to another path.
            for flip in (False, True):
                if flip and max(lens) > 1:
                    continue
                fixed['uncolored'] += 1
                for u in ENDS:
                    for v in ENDS:
                        if any(u[i] != (v if flip else u)[p[i]] or
                               v[i] != (u if flip else v)[p[i]] for i in range(3)):
                            continue
                        for name, matrices in MATRICES.items():
                            fixed[name] += prod(matrices[k][a][b] for k,a,b in zip(lens,u,v))
        for name, value in fixed.items():
            x = F(factorial(n) * value, 2 * len(autos))
            assert x.denominator == 1
            answer[name] += x.numerator
    # Independent uncolored Burnside formula for n>=4.
    if n >= 4:
        assert answer['uncolored'] == factorial(n) * (comb(n+2, 2) + 3) // 12
    return dict(answer)


MATRICES = {'graviton_external': powers([0]), 'all_physical_external': powers(COLORS)}


def finite_jet():
    result = {}
    for valence in range(3, 12):
        # For n equal-valence leaves, a trivalent tree maximizes I.
        result[valence] = {'rigid_Ward_slots': valence + 1,
                           'max_tree_edges_unmarked': valence - 3}
    assert result[10]['rigid_Ward_slots'] == 11
    assert all(12 + sum(parts) >= 12 for size in range(5)
               for parts in product(range(5), repeat=size))
    archive = PUBLIC / '2-evidence' / 'order-three-code' / 'certificates.zip'
    with ZipFile(archive) as outer:
        prefix = 'certificates/order3-diagnostics/'
        with ZipFile(BytesIO(outer.read(prefix+'D2-audit.zip'))) as inner:
            d2 = json.loads(inner.read('d2-source-only-dual.json'))
        with ZipFile(BytesIO(outer.read(prefix+'ordinary-transfer/D9-ordinary-ten-wave.zip'))) as inner:
            census = json.loads(inner.read('d9-ordinary-cut-coverage.json'))
            rows = json.loads(inner.read('d9-mixed-result.json'))['physical_rows']
    value = sum(F(x)*int(a) for x,a in zip(rows,d2['raw_integer_covector']))
    assert value == F(d2['value']) and value.denominator == 1 and int(value) % 1009 == 950
    assert Counter(v for _,_,v in census['order_assignment']) == census['counts']
    assert max(max(len(q)+1, 11-len(q)) for q in census['cuts']) == 9
    assert len(rows) == len(d2['raw_integer_covector']) == 262
    return dict(arity=result, cut_counts=census['counts'], max_daughter=9,
                signed_integer_sha256=sha256(str(value).encode('ascii')).hexdigest())


def main():
    assert __debug__
    env = envelope()
    table = {}
    for n in range(1, 12):
        cubic = cubic_sector(n)
        table[n] = dict(**env[n], cubic=cubic,
                        marked_minimum_valence_two=env[n+1]['all'],
                        marked_theta=env[n+1]['theta'])
        assert cubic['uncolored'] <= env[n]['theta']
        assert cubic['uncolored'] <= cubic['graviton_external'] <= cubic['all_physical_external']
    names = [PUBLIC/'1-papers/src/order-three'/n for n in
             ('main.tex','component.tex','symbol.tex','sewing.tex','onshell.tex')]
    names += [PUBLIC/'2-evidence/two-loop/gateA'/n for n in ('GATE-A.md','GATE-A2.md')]
    names += [PUBLIC/'2-evidence/order-three-code/certificates.zip', WORK/'A0001-exact.json',
              WORK/'released-core.log', WORK.parent.parent/'two-loop-B/outbox/REPORT-B-0001.md',
              Path(__file__)]
    hashes = {}
    for p in names:
        with p.open('rb') as stream:
            hashes[str(p.relative_to(WORK.parents[3]))] = file_digest(stream, 'sha256').hexdigest()
    print(json.dumps(dict(finite_jet=finite_jet(), graphs=table,
                          raw_gravity_term_bound_n10=945**12 * 3**13,
                          raw_scalar_loop_monomials_envelope_n10=comb(21+24,24),
                          sha256=hashes), indent=2))


if __name__ == '__main__':
    main()
