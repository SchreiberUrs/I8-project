"""Exact structural checks for CHI9; no claim to evaluate a CJS obstruction.

Python >=3.11, standard library only. Outputs only beneath this script's folder.
All ranks use fractions.Fraction. There are no floating point or prime tests.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import argparse
import hashlib
import json


def add(v, k, a):
    if a:
        v[k] = v.get(k, 0) + a
        if not v[k]:
            del v[k]


def rank(columns):
    pivots = {}
    for col in columns:
        v = {i: Fraction(x) for i, x in col.items() if x}
        while v:
            k = min(v)
            a = v[k]
            if k not in pivots:
                pivots[k] = {i: x / a for i, x in v.items()}
                break
            for i, x in pivots[k].items():
                add(v, i, -a*x)
    return len(pivots)


def determinant(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    n = len(a)
    assert all(len(row) == n for row in a)
    det = Fraction(1)
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            det = -det
        v = a[j][j]
        det *= v
        for i in range(j+1, n):
            scale = a[i][j]/v
            for k in range(j+1, n):
                a[i][k] -= scale*a[j][k]
            a[i][j] = 0
    return det


def seven_hook():
    p = Path(__file__).resolve().parent/'SEVEN-HOOK-INPUT.json'
    data = p.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == '714f2ee6adcda0c5f86f409d7fab836f60b86b36e3ef904fc84cdda1945c7f54'
    a = json.loads(data)
    H = [[Fraction(x) for x in row] for row in a['hook_matrix']]
    ell = a['left_kernel']
    assert len(H) == 6 and all(len(row) == 12 for row in H)
    assert ell == [44, 84, 44, -112, -55, 28]
    assert all(sum(ell[i]*H[i][j] for i in range(6)) == 0 for j in range(12))
    assert rank([{i: H[i][j] for i in range(6)} for j in range(12)]) == 5
    source_det = determinant(a['source_matrix'])
    target_det = determinant(a['target_basis'])
    minor = a['hook_minor']
    hook_det = determinant([[H[i][j] for j in minor['cols']] for i in minor['rows']])
    assert source_det == Fraction(a['source_minor']) == 4245696000
    assert target_det == Fraction(a['target_minor']) == -1658880
    assert hook_det == Fraction(minor['det']) == 25719120000
    # At least one true target basis vector is detected; this is not an
    # evaluation on the actual sewn CJS source.
    target_reads = [sum(ell[i]*Fraction(a['target_basis'][i][j]) for i in range(6))
                    for j in range(6)]
    assert any(target_reads)
    return dict(input_sha256=digest, source_determinant=str(source_det),
                target_determinant=str(target_det), hook_determinant=str(hook_det),
                hook_rank=5, target_dimension=6, cokernel_multiplicity=1,
                left_kernel=ell, target_rows=a['target_rows'],
                integer_scaled_target_reads=[str(x) for x in target_reads],
                qualification="Exact replay of archived matrices. Complete physical-model identification is imported; the actual CJS source value and restricted-observation image are NOT evaluated.")


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a, n):
    r = [1]
    for _ in range(n):
        r = mul(r, a)
    return r


def ceiling(m):
    return 3*m-7-(m % 2 == 0)


def boost_windows():
    # Total 256-state screen character, including both parities, from
    # Sym^2_0(V9) + wedge^3(V9) + (V9 tensor S16 - S16).
    vector = [-1]*4 + [0] + [1]*4
    metric = Counter(vector[i]+vector[j] for i in range(9) for j in range(i, 9))
    metric[0] -= 1
    threeform = Counter(sum(vector[i] for i in t) for t in combinations(range(9), 3))
    spinor = Counter({k-2: comb(4, k) for k in range(5)})
    gravitino = Counter()
    for a in vector:
        for b, c in spinor.items():
            gravitino[a+b] += c
    gravitino.subtract(spinor)
    boson = metric+threeform
    assert boson == gravitino
    assert sum(metric.values()) == 44 and sum(threeform.values()) == 84
    assert sum(gravitino.values()) == 128
    character = [2*boson[3-j] for j in range(7)]
    assert character == [8, 32, 56, 64, 56, 32, 8]
    assert character == [8*x for x in mul([1, 0, 1], [1, 4, 6, 4, 1])]
    out = []
    for m in range(3, 10):
        c = power(character, m)
        weights = list(range(ceiling(m)+2, 3*m+1, 2))
        # Each parity contributes half, as the one-leg characters agree.
        dims = {str(w): c[3*m-w]//2 for w in weights}
        assert all(c[3*m-w] % 2 == 0 for w in weights)
        out.append(dict(arity=m, ceiling=ceiling(m), forbidden_weights=weights,
                        ray_powers=[(20-w)//2 for w in weights],
                        even_tensor_fibre_dimensions=dims, sum=sum(dims.values())))
    return dict(one_leg_character=character, windows=out,
                nine_leg_stripped_top_even_dimension=8**9//2,
                qualification="Raw generic state-fibre counts, not invariant polynomial or Ward cohomology dimensions.")


def channels():
    rows = []
    parity = degree = survivors = 0
    for a in range(2, 6):
        count = comb(10, a)//(2 if a == 5 else 1)
        k, ell = a+1, 11-a
        for j in range(4):
            if ceiling(k)+ceiling(ell) < 22:
                status = "even ceiling"
                parity += count
            elif 2+6*j < ceiling(k) or 2+6*(3-j) < ceiling(ell):
                status = "negative odd polynomial degree"
                degree += count
            else:
                assert 2+6*j == ceiling(k) and 2+6*(3-j) == ceiling(ell)
                status = "survives"
                survivors += count
            rows.append(dict(external_split=[a, 10-a], cuts=count,
                             daughter_arities=[k, ell], orders=[j, 3-j], status=status))
    assert (parity, degree, survivors) == (984, 765, 255)
    return dict(rows=rows, assignments=parity+degree+survivors,
                parity_exclusions=parity, degree_exclusions=degree, survivors=survivors)


def ce_calculation():
    # CE of the 2-step algebra with four generators a_i and six z_ij,
    # d z_ij = a_i wedge a_j. Exterior masks have length ten.
    pairs = list(combinations(range(4), 2))
    weights = [tuple(-int(j == i) for j in range(4)) for i in range(4)]
    weights += [tuple(-int(j in p) for j in range(4)) for p in pairs]

    def wedge(i, j):
        if i & j:
            return 0, 0
        inversions = sum((i >> (b+1)).bit_count() for b in range(10) if j >> b & 1)
        return i | j, (-1 if inversions % 2 else 1)

    def differential(mask):
        out = {}
        for k in range(4, 10):
            if mask >> k & 1:
                i, j = pairs[k-4]
                target, sign = wedge((1 << i) | (1 << j), mask ^ (1 << k))
                add(out, target, sign*(-1 if (mask & ((1 << k)-1)).bit_count() % 2 else 1))
        return out

    groups = defaultdict(list)
    ds = {m: differential(m) for m in range(1024)}
    for mask in range(1024):
        q = mask.bit_count()
        j = (mask & 15).bit_count()+2*(mask >> 4).bit_count()
        weight = tuple(sum(weights[k][i] for k in range(10) if mask >> k & 1) for i in range(4))
        groups[q, j, weight].append(mask)
        square = {}
        for n, c in ds[mask].items():
            for t, x in ds[n].items():
                add(square, t, c*x)
        assert not square
    ranks = {key: rank([ds[m] for m in masks]) for key, masks in groups.items()}
    cohom = defaultdict(Counter)
    for (q, j, weight), masks in groups.items():
        d = len(masks)-ranks[q, j, weight]-ranks.get((q-1, j, weight), 0)
        assert d >= 0
        if d:
            cohom[q, j][weight] = d
    betti = [sum(sum(ch.values()) for (q, _), ch in cohom.items() if q == degree)
             for degree in range(11)]
    assert betti == [1, 4, 20, 56, 84, 90, 84, 56, 20, 4, 1]
    unblocked_ranks = [rank([ds[m] for m in range(1024) if m.bit_count() == q])
                       for q in range(11)]
    assert unblocked_ranks == [sum(r for (degree, _, _), r in ranks.items() if degree == q)
                               for q in range(11)]
    raw = defaultdict(Counter)
    for (q, j, weight), masks in groups.items():
        raw[q, j][weight] = len(masks)
    rho = (3, 2, 1, 0)

    def multiplicity(ch, j, s, dual):
        if dual:
            if (s-j) % 4:
                return 0
            k = (s-j)//4
            lam = (k, k, k, k-s)
        else:
            if (-j-s) % 4:
                return 0
            k = (-j-s)//4
            lam = (k+s, k, k, k)
        ans = 0
        for p in permutations(range(4)):
            sign = -1 if sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)) % 2 else 1
            ans += sign*ch[tuple(lam[i]+rho[i]-rho[p[i]] for i in range(4))]
        assert ans >= 0
        return ans

    zero = [(4-q+j//3, q, j) for (q, j), ch in sorted(cohom.items()) if j % 3 == 0 and sum(ch.values())]
    assert zero == [(4, 0, 0), (3, 2, 3), (2, 4, 6), (1, 6, 9), (1, 7, 12), (0, 9, 15)]
    puncture = []
    for (q, j), ch in sorted(cohom.items()):
        if j % 3:
            continue
        for p in (0, 3):
            for s in range(5):
                copies = multiplicity(ch, j, s, bool(p))
                ell = -s-4 if p else s
                twice_offset = 6+j//3-2*q-2*p-ell
                if copies and twice_offset % 2 == 0:
                    puncture.append((twice_offset//2, q, j, p, s, copies))
    candidates = {}
    for m in (7, 8, 9):
        candidates[str(m)] = dict(
            formal_zero=[list(x[1:]) for x in zero if x[0] == m-6],
            punctured=[list(x[1:]) for x in puncture if x[0] == m-12 and 19-x[1]-x[3] >= 0],
            open=[q for q in (0, 3, 4, 7) if 3*(m-2) == 42-q and 20-q >= 0])
    return dict(cochain_dimension=1024, differential_squared_zero=True,
                betti=betti, unblocked_differential_ranks=unblocked_ranks,
                total_cohomology_dimension=sum(sum(ch.values()) for ch in cohom.values()),
                formal_offset_rows=zero, punctured_offset_rows=puncture,
                order_three_candidates=candidates,
                qualification="Exact CE calculation; geometric comparisons and actual source evaluations are separate inputs.")


def soft_inventory():
    offsets = {5: (0,), 4: (0, 2), 3: (0, 2, 3, 5)}
    out = {}
    for m in (7, 8, 9):
        rows = []
        for k in range(1, m-1):
            h = m-k
            for r in range(1, min(5, h-1)+1):
                permitted = None if r < 3 else [
                    [b, b4, i] for b in range(k+1) for b4 in range(b+1)
                    for i, delta in enumerate(offsets[r]) if 30-3*m-b-b4 == delta]
                rows.append(dict(zero_legs=k, hard_legs=h, rank=r,
                                 labelled_zero_sets=comb(m, k), candidates=permitted))
        out[str(m)] = rows
    assert [r['candidates'] for r in out['7'] if r['zero_legs'] == 3 and r['rank'] == 3] == [[[2, 2, 3], [3, 1, 3], [3, 3, 2]]]
    return out


def sizes():
    # Off-shell metric(66), three-form(165), vector-spinor(352).
    # Polarized, conservation imposed, before mass shell/gauge/Spin/Bose.
    def raw(m, g, W=20):
        k = 11*(m-1)
        return comb(31+g, g)*sum(
            comb(m, f)*231**(m-f)*352**f*comb(k+d-1, d)
            for f in range(m+1) if (g-f) % 2 == 0
            for d in [W+(g-f)//2] if d >= 0)
    upper = {str(m): {str(g): raw(m, g) for g in range(3)} for m in (7, 8, 9)}
    return dict(
        seven_eligible_quotient_upper=184+941+1106+2+1,
        seven_eligible_quotient_lower=761+1,
        seven_remaining_upper=2234-762,
        seven_eligible_contact_upper=954+2231+1,
        seven_square_entries=2234**2,
        seven_square_8byte_storage=8*2234**2,
        seven_square_32byte_storage=32*2234**2,
        seven_square_64byte_storage=64*2234**2,
        raw_polarized_coefficient_upper=upper,
        raw_weight52_primitive_upper={str(m): raw(m, 0, 52) for m in (8, 9)},
        raw_dense_rational_entry_counts={str(m): raw(m, 0)*raw(m, 1) for m in (7, 8, 9)},
        qualification="Seven bounds imported from stated Gram-extension hypotheses. Raw counts are spanning bounds, not cohomology dimensions or measured solve costs.")


def logical_controls():
    # Q: Q[x] -> Q[x], Q(b)=x^2 b.  T=x is not in im Q,
    # vanishes in the residue fibre at x=0, and x*T=Q(1).
    columns = [{2: 1}, {3: 1}, {4: 1}]
    source = {1: 1}
    assert rank(columns) == 3 and rank(columns+[source]) == 4
    assert rank(columns+[{2: 1}]) == 3
    # b6 -> z6+z7, h6 -> z7. Fixing b6 alone gives a false
    # apparent next obstruction; its homogeneous choice h6 removes it.
    full = [{0: 1, 1: 1}, {1: 1}]
    assert rank(full) == rank(full+[{0: 1}]) == 2
    assert {i: full[0].get(i, 0)-full[1].get(i, 0) for i in (0, 1)} == {0: 1, 1: 0}
    return dict(gram_control_ranks=[3, 4], dressed_control_rank=3,
                compatible_choice_ranks=[2, 2],
                qualification="Algebraic countermodels to invalid inferences; neither is a physical CJS witness.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    assert __debug__
    result = dict(status="STRUCTURAL_CHECKS_PASSED_PHYSICAL_CLASS_UNDECIDED",
                  arithmetic="integers and fractions.Fraction only",
                  boost=boost_windows(), channels=channels(), collinear=ce_calculation(),
                  seven_hook=seven_hook(), soft=soft_inventory(), sizes=sizes(),
                  logical_controls=logical_controls())
    data = json.dumps(result, indent=2, ensure_ascii=False)+'\n'
    if args.output:
        dest = args.output.resolve()
        if dest.parent != Path(__file__).resolve().parent:
            raise SystemExit('Output must be beside this replay.')
        dest.write_bytes(data.encode('utf-8'))
    print(json.dumps(dict(status=result['status'],
                         receipt_sha256=hashlib.sha256(data.encode()).hexdigest(),
                         forbidden_boost_windows=result['boost']['windows'],
                         collinear_candidates=result['collinear']['order_three_candidates'],
                         seven_quotient_range=[762, 2234]), indent=2))


if __name__ == '__main__':
    main()
