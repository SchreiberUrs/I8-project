"""Exact finite controls for the exchange proof, independent of S3 output."""
import ast
import itertools
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_normalization import det, order_sign
from check_orientation import npy_values

PACKAGE = HERE.parent / "strategy/agent-B/stages/package-v1.1"
source = ast.parse((PACKAGE / "i8theta.py").read_text())
names = {"valid_patterns", "sigma", "hub_ends", "canonical", "orbit"}
constants = {"SHAPES", "V", "IN_END", "OUT_END", "OPP", "flat"}
nodes = [n for n in source.body if isinstance(n, ast.FunctionDef) and n.name in names
         or isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
         and n.targets[0].id in constants]
api = {"itertools": itertools}
exec(compile(ast.Module(body=nodes, type_ignores=[]), "package, selected definitions", "exec"), api)
shape_list, directions = api["SHAPES"], api["V"]
frames = npy_values((PACKAGE / "released_tests.npy").read_bytes(), "|i1", (262, 8, 8), "b")
neutral = [frames[8*j:8*j+4] + (0,) for j in range(8)]
momentum = neutral + [(0, 0, 0, 0, 1), tuple(-sum(c) for c in zip(*neutral))[:4]+(-1,)]


def jacobian(place):
    return det([[s*h for s in directions[a] for h in momentum[leg]]
                for a, path in enumerate(place) for leg in path])


def mu_pairs(shape, pattern):
    h1, h2, kinds = pattern
    for hub, right in ((h1, False), (h2, True)):
        if hub[0] == "BF":
            yield [(a, shape[a]-1 if right else 0) for a in range(3) if a != hub[1]]
    for a, path in enumerate(kinds):
        for j, kind in enumerate(path):
            if kind == "B":
                yield [(a, j), (a, j+1)]


def check_colors(shape):
    universe = set(api["valid_patterns"](shape))
    edges = [(a, e) for a, L in enumerate(shape) for e in range(L)]
    ops = [("reverse", (0, 1, 2))]
    for a in range(2):
        if shape[a] == shape[a+1]:
            order = list(range(3))
            order[a], order[a+1] = order[a+1], order[a]
            ops.append(("swap", order))
    checks = 0
    for op, order in ops:
        def image(edge):
            a, e = edge
            return order[a], (shape[a]-1-e if op == "reverse" else e)
        edge_sign = order_sign([image(e) for e in edges])
        def hub(h):
            return h if h[1] is None else (h[0], order[h[1]])
        for pattern in universe:
            h1, h2, kinds = pattern
            if op == "reverse":
                flip = {"B": "B", "J": "J", "Sp": "Sm", "Sm": "Sp"}
                new = h2, h1, tuple(tuple(flip[k] for k in reversed(path)) for path in kinds)
            else:
                new = hub(h1), hub(h2), tuple(kinds[i] for i in order)
            assert new in universe
            pairs = list(mu_pairs(shape, pattern))
            assert len(pairs) == 6
            bf_sign = (-1)**sum(image(p) > image(q) for p, q in pairs)
            assert api["sigma"](shape, *new) == edge_sign*bf_sign*api["sigma"](shape, *pattern)
            checks += 1
    print("shape", shape, "colors", len(universe), "generator-color checks", checks)


def paths_test():
    shape = (3, 5, 5)
    def exchange(place):
        return tuple(tuple(17-l if l >= 8 else l for l in p) for p in place)
    def canonical(place):
        return min(api["orbit"](shape, place), key=api["flat"])
    for a in itertools.combinations(range(8), 2):
        rest = [i for i in range(8) if i not in a]
        for b in itertools.combinations(rest, 3):
            c = tuple(i for i in rest if i not in b)
            p = a, (8,)+b, (9,)+c
            d = jacobian(p)
            if not d:
                continue
            raw = exchange(p)
            target = canonical(raw)
            assert api["canonical"](shape, p) and not api["canonical"](shape, raw)
            assert target == (raw[0], raw[2], raw[1]) and canonical(exchange(target)) == p
            assert jacobian(raw) == d and jacobian(target) == -d
            print("nonzero 355 representative", p, "D", d, "canonical partner", target, "D", -d)
            return
    raise AssertionError("no nonzero witness")


def check_currents(shape):
    m = [length-1 for length in shape]
    it = iter(range(10))
    place = [tuple(next(it) for _ in range(n)) for n in m]
    # Choose distinct rational path weights and nonsymmetric segment spacings.
    x = (F(2, 11), F(3, 11), F(6, 11))
    lam = [[F(i, L*(L+1)//2) for i in range(1, L+1)] for L in shape]
    def currents(pl, weights, spacings):
        prefix, means = [], []
        for labels, space in zip(pl, spacings):
            partial = [(0,)*5]
            for leg in labels:
                partial.append(tuple(a+b for a, b in zip(partial[-1], momentum[leg])))
            prefix.append(partial)
            means.append(tuple(sum(w*p[l] for w, p in zip(space, partial)) for l in range(5)))
        total = tuple(map(sum, zip(*means)))
        return [[tuple(weights[a]*total[k]-means[a][k]+p[k] for k in range(5))
                 for p in path] for a, path in enumerate(prefix)]
    old = currents(place, x, lam)
    rev = currents([p[::-1] for p in place], x, [s[::-1] for s in lam])
    for a in range(3):
        for p, q in zip(old[a], reversed(rev[a])):
            assert all(u == -v for u, v in zip(p, q))
    for a in range(2):
        if shape[a] == shape[a+1]:
            idx = list(range(3))
            idx[a], idx[a+1] = idx[a+1], idx[a]
            new = currents([place[i] for i in idx], [x[i] for i in idx], [lam[i] for i in idx])
            assert new == [old[i] for i in idx]


if __name__ == "__main__":
    for shape in shape_list:
        check_colors(shape)
        check_currents(shape)
    paths_test()
    print("All exact controls passed.")
