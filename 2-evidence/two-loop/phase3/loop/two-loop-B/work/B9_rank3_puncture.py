"""Flavour overlap and support at the nonsoft three-plane in the ten-wave normal symbol."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

from B9_rank3_restriction import W, json, sha256, spin_mult


def pieri_exterior(shape, b, n=6):
    start = shape + (0,) * (n - len(shape))
    result = []
    for raised in combinations(range(n), b):
        a = tuple(v + int(i in raised) for i, v in enumerate(start))
        if all(a[i] >= a[i + 1] for i in range(n - 1)):
            result.append(tuple(v for v in a if v))
    return sorted(result)


def dim(shape, n=6):
    v = shape + (0,) * (n - len(shape))
    c = prod(Fraction(v[i] - v[j] + j - i, j - i)
             for i in range(n) for j in range(i + 1, n))
    assert c.denominator == 1
    return int(c)


def check_tangent():
    # On g=x tensor y with x=e_+, the tangent image is A tensor y
    # in the normal form with the constant B change on the output.
    # E*(e_- tensor w)=e_+ tensor w. Pair against the annihilator of y.
    counts = 0
    for u, v, p, q in product(range(-2, 3), repeat=4):
        d = u*q-v*p
        if not d:
            continue
        quotient = (-v, u)
        for z in (-2, -1, 1, 2):
            assert quotient[0]*z*p + quotient[1]*z*q == z*d
            counts += 1
    return counts


def run():
    n, t = 6, 7
    old = W / "B9-rank3-plane.json"
    plane = json.loads(old.read_bytes())["first_page_candidates"]["10"]
    candidates, bounds = [], []
    for r in plane:
        k, D, a, b, e, s = (r[h] for h in
                            ("geometric","normal_order","c_degree","K_holes","E_holes","symN"))
        target = pieri_exterior((a,) + (1,)*e, b)
        assert sum(map(dim, target)) == dim((a,) + (1,)*e)*comb(n, b)
        overlap = []
        if 6 <= D <= 12 and 0 <= s <= D and (D-s) % 2 == 0:
            j = (D-s)//2
            lam = (D-j, j) if j else (D,)
            src = pieri_exterior(lam, D-6)
            assert sum(map(dim,src)) == dim(lam)*comb(n,D-6)
            overlap = sorted(set(src).intersection(target))
        if overlap:
            assert k == e and k <= 1
            assert overlap == target
            cap = sum(map(dim,overlap))*spin_mult(t,s)
            bounds.append(dict(k=k,D=D,s=s,dimension_upper=cap))
        candidates.append(dict(k=k,D=D,a=a,b=b,e=e,s=s,spin_y_max=r["line_B"]+s,
                               common_flavours=overlap))
    assert [(u["k"],u["D"]) for u in bounds] == [(0,6),(0,7),(1,6),(1,7),(1,8),(1,9)]
    # At k=1 and D>=6, max B degree is <= -1, before taking any invariants.
    for r in (v for v in plane if v["geometric"] == 1 and v["normal_order"] >= 6):
        assert r["line_B"] + t < 0
    target = W/"B9-rank3-puncture.json"
    data = dict(candidates=candidates,possible_image=bounds,linear_derivative_checks=check_tangent(),
                inputs={p.name:sha256(p.read_bytes()).hexdigest()
                        for p in (Path(__file__),old,W/"B9-rank3-restriction.json",
                                  W/"B9-rank3-ambient.json")})
    target.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    print(bounds,sha256(target.read_bytes()).hexdigest(),flush=True)


if __name__ == "__main__":
    run()
