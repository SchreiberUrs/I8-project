"""Reuse shared lower period geometry on reflected ordinary sites of the positive-jet schedules."""
import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import fsum
from time import perf_counter, process_time
from price_root_profiles import A, COST, ULTRA, WORKSPACE, check_stop, read
from bench_b21_join import single_core

B = WORKSPACE / "loop" / "two-loop-B" / "work"


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(n, x):
    return tuple(n * v for v in x)


def dot(a, b):
    return sum(a[i] * b[i + 5] + a[i + 5] * b[i] for i in range(5)) + a[10] * b[10]


def base_vector(entries):
    return tuple(Q(entries.get(i, 0)) for i in range(11))


def matrix_rank(rows):
    a = [list(map(Q, x)) for x in rows]
    k = 0
    for j in range(len(a[0])):
        idx = next((i for i in range(k, len(a)) if a[i][j]), None)
        if idx is None:
            continue
        a[k], a[idx] = a[idx], a[k]
        for i in range(k + 1, len(a)):
            amount = a[i][j] / a[k][j]
            a[i] = [x - amount * y for x, y in zip(a[i], a[k])]
        k += 1
    return k


def curve(p, q):
    l = base_vector({0: 1, 1: 2, 5: -6, 6: 3})
    h = base_vector({5: 1})
    alpha = [dot(x, l) for x in p]
    assert dot(l, l) == dot(h, h) == 0 and dot(l, h) == 1 and all(alpha)
    u = [add(x, scale(-a, h), scale(-dot(x, h), l)) for a, x in zip(alpha, p)]
    z = base_vector({1: 1})
    w0 = add(z, scale(-dot(z, l), h), scale(-dot(z, h), l))
    n = len(p)
    w = [w0, scale(-1, w0)] + [scale(0, w0)] * (n - 2)
    norm1 = base_vector({2: 1, 7: -1})
    norm2 = base_vector({3: 1, 8: -1})
    v = [add(scale((i * 5 + 3) % 9 - 4, norm1), scale(((i * i + 2) % 7 - 3) if q == 2 else 0, norm2)) for i in range(n - 1)]
    v.append(scale(-1, add(*v)))
    d1 = sum(dot(x, y) / a for x, y, a in zip(u, w, alpha))
    d2 = sum(dot(y, y) / a for y, a in zip(w, alpha))
    d3 = sum(dot(y, y) / a for y, a in zip(v, alpha))
    assert d1 and d3
    def at(s):
        t = -2 * d1 * s / (d3 + d2 * s * s)
        gamma = s * t
        y = [add(x, scale(gamma, z), scale(t, vel)) for x, z, vel in zip(u, w, v)]
        return [add(scale(a, h), x, scale(-dot(x, x) / (2 * a), l)) for a, x in zip(alpha, y)]
    assert at(Q(0)) == p
    return at


def diagonals(x, q):
    return (x[0] + x[5], x[1] + x[6], x[0] - x[5], x[1] - x[6], *(2 * x[2 + j] for j in range(q)))


def physical_controls():
    # Use the archived Gaussian and projective moment map on actual on-shell deformations.
    sys.path.insert(0, str(A))
    from A0012_multiray_period import project, shifts
    fixture = next(f for f in read(B / "B19-pauli-inputs.json")["fixtures"] if f["rank"] == 4)
    p = [tuple(map(Q, x)) for x in fixture["momenta"]]
    out = []
    for q in (1, 2):
        check_stop()
        at = curve(p, q)
        for s in (Q(1, 13), Q(1, 19)):
            lo, hi = at(-s), at(s)
            assert all(dot(x, x) == 0 for x in hi + lo)
            assert not any(add(*hi)) and not any(add(*lo))
            assert matrix_rank(hi) == matrix_rank(lo) == 4 + q
            for x, y in zip(hi, lo):
                assert all(y[i] == (-x[i] if i in (2, 3, 7, 8) else x[i]) for i in range(11))
            masses = []
            for k in range(2, 5):
                for ids in combinations(range(len(p)), k):
                    a, b = (add(*(z[i] for i in ids)) for z in (hi, lo))
                    m = dot(a, a)
                    assert m and m == dot(b, b)
                    masses.append(m)
            lines = [shifts(list(map(lambda x: diagonals(x, q), site))) for site in (hi, lo)]
            samples = []
            for power in (0, 1, 2):
                exps = (1, 0, 0, 0, power) + ((0,) if q == 2 else ())
                # Two exact source components, including the differentiated normal slot.
                rows = [(0, 1, {(exps, 2): (3, -5)}, 1, 0)]
                start = perf_counter()
                pos = project(lines[0], rows)[0]
                middle = perf_counter()
                neg = project(lines[1], rows)[0]
                end = perf_counter()
                assert all(pos) and all(a * (-1) ** power == b for a, b in zip(pos, neg))
                samples.append(dict(power=power, strict=str(pos[0]), normal=str(pos[1]),
                                    positive_s=middle-start, negative_s=end-middle))
            out.append(dict(rank=4+q, parameter=str(s), proper_independent_masses=len(masses),
                            min_abs_mass=str(min(map(abs,masses))), period_components=samples))
    return out


def sites():
    base = read(ULTRA / "common-ordinary-periods.json")
    earlier = read(A / "A0022-price-joint1.json")
    b19 = read(B / "B19-sites.json")["sites"]
    geometry = read(A / "A0021-price-pooled.json")
    rates = [read(A / "A0021-complete-price.json")["rank_five_phases"], geometry["phases"]]
    records = []
    per_rank = list(base["periods_by_rank"][:2])
    for rank, sheet in zip((5, 6), rates):
        old_total = 0
        new_total = 0
        for ar, record in b19.items():
            n = int(ar)
            levels = record["nonzero_jet_schedule"][str(rank - 4)]["nested_node_counts"]
            old = sum(levels)
            assert old == earlier["all_common_sites"][rank - 3][ar]
            new = sum(levels[::2])
            geoms = sum(geometry["all_species_blind_geometries"][ar])
            rate = max(sheet[str(k)]["common"] for k in range(4, max(4, n+n%2)+1, 2))
            old_total += old * geoms * rate
            new_total += new * geoms * rate
            records.append(dict(arity=n, rank=rank, old_sites=old, new_period_sites=new,
                                geometries_per_site=geoms, tariff=rate))
        assert abs(old_total - base["periods_by_rank"][rank - 3]) < 1
        per_rank.append(new_total)
    schedules = {}
    for memo in ("88", "92"):
        data = read(COST / ("morning-combined-" + memo + ".json"))
        lower = read(COST / data["lower_source"])
        assert max(e[1] for cell in lower["cells"] for e in cell["events"]) == 6
        assert abs(data["lower_shared_periods"] - base["periods"]) < 1
        periods = fsum(per_rank)
        schedules[memo] = {}
        for label in ("small", "alternative", "smallest_support"):
            o = data[label]
            new_price = fsum((data["lower_graphs"], periods, o["upper"]))
            assert abs((o["total"] - new_price) - (base["periods"] - periods)) < 1
            schedules[memo][label] = dict(total=new_price, upper=o["upper"], upper_nodes=o["upper_nodes"],
                                           saving_percent=100*(1-new_price/data["original"]))
    return dict(rows=records, old_per_rank=base["periods_by_rank"], new_per_rank=per_rank,
                old_periods=base["periods"], new_periods=fsum(per_rank),
                removed_unused_rank_seven=base["periods_by_rank"][-1],
                saving=base["periods"]-fsum(per_rank), schedules=schedules)


def main():
    check_stop()
    single_core()
    start = process_time()
    output = sites()
    output["controls"] = physical_controls()
    output["cpu_s"] = process_time() - start
    check_stop()
    (COST / "reflected-lower-periods.json").write_text(json.dumps(output, indent=2) + "\n", encoding="ascii")
    print("Per-rank sites", [(r["rank"], r["arity"], r["old_sites"], r["new_period_sites"]) for r in output["rows"]])
    print("Periods", output["old_periods"], output["new_periods"], "saved", output["saving"])
    print("Prices", output["schedules"], "CPU", output["cpu_s"])


if __name__ == "__main__":
    main()
