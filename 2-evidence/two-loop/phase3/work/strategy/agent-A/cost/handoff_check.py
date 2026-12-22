"""Audit the final overnight totals and paired-plane certificate from saved data alone."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, permutations
from math import fsum, prod
from pathlib import Path
import json
from time import process_time

COST = Path(__file__).resolve().parent
PATTERN = (2, 2, 1, 1, 1, 1)
RECOILS = ((21, -84, -15, 38), (21, -84, -27, 46))


def check_stop():
    if any((p / "STOP").exists() for p in (COST.parent, COST.parent.parent)):
        raise SystemExit("STOP")


def read(name):
    return json.loads((COST / (name + ".json")).read_bytes())


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def determinant(rows):
    n = len(rows)
    return sum((-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
               * prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def audit_centers(data):
    """Reconstruct frequencies and every charged mass directly from the printed center matrices."""
    bad = [set(), set()]
    per_center = []
    for center in data["centers"]:
        matrix = [list(map(Q, row)) for row in center["center"]]
        assert determinant(matrix) == 1
        raw = [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1), (1,2,3,4), (2,4,6,8)]
        freq = [tuple(dot(h, row) for row in matrix) for h in raw]
        assert freq == [tuple(map(Q, h)) for h in center["centered_frequencies"]]
        assert tuple(dot(PATTERN, col) for col in zip(*freq)) == (4, 2, 2, 3)
        projections = [[dot(r, h) for h in freq] for r in RECOILS]
        checked = 0
        for subset in product(*(range(i + 1) for i in PATTERN)):
            if not any(subset) or subset == PATTERN:
                continue
            a, b = (dot(subset, v) for v in projections)
            assert a and b
            bad[0].add(-a / b)
            bad[1].add(-b / a)
            checked += 2
        assert checked == center["checked_masses"] == 284
        per_center.append(checked)
    return bad, per_center


def audit_quadrature():
    rule = read("anchored-upper-pencil")
    support = read("paired-normal-support-transport")
    control = read("paired-normal-controls-transport")
    bad, mass_counts = audit_centers(rule)
    assert len(rule["terms"]) == len(support["rows"]) == 52
    assert {t["site"] for t in rule["terms"]} == {0, 1, 2}
    for j, roots in enumerate(support["excluded_mass_roots"]):
        assert bad[j] <= set(map(Q, roots))
    by_key = {}
    tests = 0
    max_bits = 0
    for r in control["reduced_rules"]:
        j, k, l, pole = r["j"], r["K"], r["L"], Q(r["control_pole"])
        key = (j, k, l, pole)
        assert key not in by_key
        nodes, weights = list(map(Q, r["nodes"])), list(map(Q, r["weights"]))
        assert len(nodes) == len(set(nodes)) == len(weights) == k + l - 1
        assert set(nodes).isdisjoint(bad[j] | {Q(-1), pole})
        for node in nodes:
            max_bits = max(max_bits, node.numerator.bit_length(), node.denominator.bit_length())
        for point, order, evaluation in ((-1, k, 1), (pole, l, 0)):
            for power in range(1, order + 1):
                assert sum(w / (x - point) ** power for x, w in zip(nodes, weights)) == evaluation
                tests += 1
        by_key[key] = len(nodes)
    visits = Counter()
    integer_count = 0
    for each in support["rows"]:
        assert len(each) == 4
        for axis, r in enumerate(each):
            key = (axis // 2, r["K"], r["L"], Q(r["control_pole"]))
            visits[key] += 1
            integer_count += 2 * (r["K"] + r["L"])
    assert set(visits) == set(by_key)
    count = 2 * sum(t * by_key[key] for key, t in visits.items())
    assert (sum(visits.values()), count, tests, max_bits) == (208, 4728, 292, 165)
    assert count == control["regular_ordinary_occurrences"] and integer_count == support["nodes"]
    physical = control["physical"]
    assert Q(physical[0]["target"]) == Q(physical[0]["paired"]) != 0
    assert Q(physical[1]["raw_ambient"]) and Q(physical[1]["paired_ambient"]) == 0
    assert Q(physical[1]["paired_plane_tail"])
    primes = read("anchored-controls-pencil")["controls"]
    assert len({r["prime"] for r in primes}) == 3
    assert all(r["columns"] == 376 and r["normalized"] == 80 for r in primes)
    assert all(len(r["fully_labelled_source"]) == 3 and all(v["source"] for v in r["fully_labelled_source"]) for r in primes)
    return dict(centers=len(mass_counts), mass_checks_per_center=mass_counts, strict_products=52,
                hard_factors=sum(visits.values()), distinct_rules=len(by_key), basis_tests=tests,
                largest_node_bits=max_bits, integer_occurrences=integer_count, ordinary_occurrences=count,
                primes=[r["prime"] for r in primes])


def audit_forecasts(upper_count):
    result = {}
    for memo in ("88", "92"):
        check_stop()
        data = read("morning-combined-" + memo)
        ledger = read("cycle6-closinghub-portfolio-" + memo)
        remaining = ledger["capacity"]
        for cell in ledger["cells"]:
            remaining -= cell["spent"]
            assert remaining == cell["residual"]
        assert remaining == 0
        lower = fsum(c["tariff"] * c["spent"] for c in ledger["cells"])
        assert abs(lower - data["lower_graphs"]) < 8
        for offer in data["offers"]:
            assert abs(fsum((lower, data["lower_shared_periods"], offer["upper"])) - offer["total"]) < 8
            assert offer["ceiling"] == ledger["capacity"] + offer["upper_nodes"]
        assert data["small"] == min((o for o in data["offers"] if o["kind"] == "small"), key=lambda o: o["total"])
        assert data["alternative"] == min(data["offers"], key=lambda o: o["total"])
        assert upper_count < min(o["upper_nodes"] for o in data["offers"])
        prev = read("cycle8-combined-" + memo)
        small = data["small"]["total"]
        result[memo] = dict(paid_intervals=len(ledger["cells"]), priced_offers=len(data["offers"]),
                            lower_graphs_by_cell=lower, lower_periods=data["lower_shared_periods"],
                            lower_capacity=ledger["capacity"], original=data["original"],
                            small_wave=small, mixed_wave=data["alternative"]["total"],
                            small_saving_vs_cycle8=prev["small"]["total"] - small,
                            small_saving_percent=100 * (1 - small / data["original"]),
                            mixed_saving_percent=100 * (1 - data["alternative"]["total"] / data["original"]),
                            lower_fraction_small=(lower + data["lower_shared_periods"]) / small,
                            best_support_ceiling=upper_count + ledger["capacity"])
    return result


def final_period_offers(forecasts):
    paired = read("reflected-lower-periods")
    four = read("rank-four-period-sites")
    standalone = "standalone_sites"
    shared = "shared_sites"
    assert [r["shared_sites"] for r in four["rows"]] == [1, 4, 27, 143, 624]
    assert [r["standalone_sites"] for r in four["rows"]] == [5, 14, 63, 290, 1413]
    assert len(paired["controls"]) == 4 and all(c["proper_independent_masses"] == 246 for c in paired["controls"])
    assert all(Q(v["strict"]) and Q(v["normal"]) for c in paired["controls"] for v in c["period_components"])
    scalar = four["scalar_five_point_control"]
    assert scalar["rank_three_row_rank"] == 4 and scalar["rank_after"] == 5 and Q(scalar["rank_four_gram_witness"])
    result = {}
    for memo, baseline in forecasts.items():
        stage = four["actual_thresholds"][memo]
        assert stage["complete_pairs"] == 66 and len(stage["partial_four"]) == 2
        assert all(r["paid_price"] >= r["full_three_price"] for r in stage["partial_four"])
        raw = read("morning-combined-" + memo)
        result[memo] = {}
        for key in ("original_four", standalone, shared):
            if key == "original_four":
                periods = fsum(paired["new_per_rank"])
                saved = paired["schedules"][memo]
            else:
                price4 = fsum(r[key] * r["cost_per_geometry_site"] for r in four["rows"])
                periods = fsum((price4, *(paired["new_per_rank"][i] for i in (0, 2, 3))))
                assert abs(periods - four["branches"][key]["periods"]) < 0.01
                saved = four["branches"][key]["totals"][memo]
            vals = {}
            for label in ("small", "alternative", "smallest_support"):
                total = fsum((baseline["lower_graphs_by_cell"], periods, raw[label]["upper"]))
                assert abs(total - saved[label]["total"]) < 2
                vals[label] = saved[label]["total"]
            result[memo][key] = dict(periods=periods, **vals)
    return result


def main():
    check_stop()
    start = process_time()
    q = audit_quadrature()
    forecasts = audit_forecasts(q["ordinary_occurrences"])
    period_offers = final_period_offers(forecasts)
    record = dict(upper=q, before_period_revision=forecasts, final_offers=period_offers, cpu_s=process_time() - start)
    check_stop()
    (COST / "morning-audit.json").write_text(json.dumps(record, indent=2) + "\n", encoding="ascii")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
