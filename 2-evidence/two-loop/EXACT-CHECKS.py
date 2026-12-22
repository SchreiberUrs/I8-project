"""Exact stage-1 bookkeeping and conditional twisted-graph checks.
No loop anomaly is computed. Run with Python 3.11+, without dependencies.
"""
from fractions import Fraction
from itertools import combinations
from math import comb, factorial
import json
from pathlib import Path


def theta(lengths):
    edges, next_vertex = [], 2
    for length in lengths:
        path = [0] + list(range(next_vertex, next_vertex + length - 1)) + [1]
        next_vertex += length - 1
        edges += list(zip(path, path[1:]))
    return next_vertex, edges


def laman_check(vertex_count, edges, dimension=6):
    assert dimension * vertex_count == (dimension - 1) * len(edges) + dimension + 1
    checked = 0
    for size in range(2, vertex_count + 1):
        for vertices in combinations(range(vertex_count), size):
            subset = set(vertices)
            edge_count = sum(u in subset and v in subset for u, v in edges)
            assert dimension * size >= (dimension - 1) * edge_count + dimension + 1
            checked += 1
    return checked


solutions = [(loops, insertions) for loops in range(3) for insertions in range(4)
             if 3 * loops + 2 * insertions == 6]
assert solutions == [(0, 3), (2, 0)]
a, c = Fraction(1, 384), Fraction(1, 491520)
assert c / a**2 == Fraction(3, 10)
assert a**3 == Fraction(1, 56623104)
# ell_11^6 = (2*pi)^2 ell_p^6; track powers of pi symbolically.
common_a, common_c = 4*a, 16*c
assert common_a == Fraction(1, 96)
assert common_c == Fraction(1, 30720)
assert common_a**3 == Fraction(1, 884736)
assert common_c/common_a**2 == Fraction(3, 10)
triples = [(a, b, 13-a-b) for a in range(1, 14) for b in range(a, 14)
           if b <= 13-a-b and a+b >= 7 and a+(13-a-b) >= 7 and b+(13-a-b) >= 7]
assert triples == [(1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5)]
checks = []
for lengths in triples:
    vertices, edges = theta(lengths)
    assert vertices == 12 and len(edges) == 13
    assert len(edges)-vertices+1 == 2
    checks.append({'path_lengths': lengths, 'vertices': vertices, 'edges': edges,
                   'vertex_subsets_checked': laman_check(vertices, edges),
                   'cubic_external_half_edges': 3*vertices-2*len(edges)})
result = {
    'scope': 'Exact arithmetic checks only; no anomaly coefficient or physical transfer computed.',
    't_degree_six_solutions_L_N': solutions,
    'R4_CPY': str(a), 'D6R4_CPY': str(c), 'ratio': str(c/a**2),
    'R4_CPY_cubed': str(a**3),
    'common_Planck_R4_coefficient': 'pi^2/96',
    'common_Planck_R4_coefficient_cubed': 'pi^6/884736',
    'twisted_two_loop_primitive_cubic_theta_graphs': checks,
    'five_times_ten_factorial_labelling_upper_bound': 5*factorial(10),
    'physical_state_tensor_entries_before_symmetries': 256**10,
    'derivative_distributions_20_among_10_factors_before_constraints': comb(29,9),
    'dense_10000_square_uint32_bytes': 4*10000**2,
    'dense_100000_square_uint32_bytes': 4*100000**2,
}
output = Path(__file__).resolve().with_name('EXACT-CHECKS.json')
output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
print(json.dumps({key: value for key, value in result.items() if key != 'twisted_two_loop_primitive_cubic_theta_graphs'}, indent=2))
print('Five theta graphs verified on every vertex subset of size >=2; 4083 subsets per graph.')
