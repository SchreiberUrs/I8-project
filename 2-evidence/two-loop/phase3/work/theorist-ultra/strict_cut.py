"""Dual-number normal cut, rational on-shell smoothing and a strict five-flux ghost line."""
import hashlib
import itertools
import json
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = {
    "loop/two-loop-B/outbox/NOTE-B-0010-12.md": "0fdecb567df05906d14c11f439df825c4fbc4ec9b44d5e831ff05bdc8098d17a",
    "work/two-loop-strategy/TWO-LOOP-PROOFS.md": "2c391439af2d3dbf538657d4b4d916542035e412bd54de8e266a4d4df3ca7e7b",
}
basis = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
zero = (0,)*5


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c*x for x in a)


def pair(a, b):
    return sum(x*y for x, y in zip(a, b))


def solve(rows, rhs):
    matrix = [list(map(F, row))+[F(b)] for row, b in zip(rows, rhs)]
    pivots = []
    for i in range(len(matrix[0])-1):
        k = len(pivots)
        if k == len(matrix):
            break
        indices = [j for j in range(k, len(matrix)) if matrix[j][i]]
        if not indices:
            continue
        j = indices[0]
        matrix[k], matrix[j] = matrix[j], matrix[k]
        d = matrix[k][i]
        matrix[k] = [x/d for x in matrix[k]]
        for j in range(len(matrix)):
            if j != k:
                d = matrix[j][i]
                matrix[j] = [x-d*y for x, y in zip(matrix[j], matrix[k])]
        pivots.append(i)
    assert len(pivots) == len(rows)
    vec = [F(0)]*(len(matrix[0])-1)
    for j, i in enumerate(pivots):
        vec[i] = matrix[j][-1]
    return tuple(vec)


def smoothing(legs, nodes):
    # Keep the net transfer fixed. Its dual displacement is zero.
    n = len(legs)
    w0 = solve([nodes[0], nodes[-1]], [-F(1, 2), -F(1, 2)])
    dual = [w0]
    for j in range(1, n-1):
        dual.append(solve([nodes[j], legs[j-1]], [-F(1, 2), pair(legs[j-1], dual[-1])]))
    dual.append(solve([nodes[n-1], legs[n-2], legs[n-1]],
                      [-F(1, 2), pair(legs[n-2], dual[-1]), pair(legs[n-1], w0)]))
    dual.append(w0)
    for node, w in zip(nodes, dual):
        assert 2*pair(node, w) == -1
    for j, h in enumerate(legs):
        assert pair(h, minus(dual[j+1], dual[j])) == 0
    return dual


def sphere_vec(axis):
    return tuple(int(j == axis) for j in range(6))


def quadrature():
    # A degree-five rational rule for the uniform probability on the 5-simplex.
    sets = [[(1,)*6], [tuple(1+2*b for b in sphere_vec(i)) for i in range(6)],
            [tuple(1+2*b for b in plus(sphere_vec(i), sphere_vec(j)))
             for i, j in itertools.combinations_with_replacement(range(6), 2)]]
    def moment(nodes, exps):
        den = sum(nodes[0])
        return sum(prod(F(v, den)**k for v, k in zip(point, exps)) for point in nodes)
    def exact(exps):
        return F(factorial(5)*prod(factorial(k) for k in exps), factorial(5+sum(exps)))
    tests = [(d, 0, 0, 0, 0, 0) for d in (0, 2, 4)]
    weights = solve([[moment(nodes, v) for nodes in sets] for v in tests], [exact(v) for v in tests])
    for indices in itertools.combinations_with_replacement(range(6), 5):
        exp = tuple(indices.count(i) for i in range(6))
        assert sum(w*moment(nodes, exp) for w, nodes in zip(weights, sets)) == exact(exp)
    return [(point, w/factorial(5)) for w, nodes in zip(weights, sets) for point in nodes]


def merge(out, key, val):
    if val:
        out[key] = out.get(key, 0)+val
        if not out[key]:
            del out[key]


def axis_apply(spin, i, create):
    out = {}
    bit = 1 << i
    for mask, val in spin.items():
        if bool(mask & bit) != create:
            sign = (-1)**((mask & (bit-1)).bit_count())
            merge(out, mask ^ bit, sign*val*(1 if create else 2))
    return out


def raising(spin, h):
    out = {}
    for i, value in enumerate(h):
        if value:
            for k, v in axis_apply(spin, i, True).items():
                merge(out, k, value*v)
    return out


def parity(mid):
    return {k: (-1)**k.bit_count()*v for k, v in mid.items()}


@lru_cache(maxsize=None)
def flux_map(i, omitted):
    axes = [a for a in range(5) if a not in (i, omitted)]
    table = {}
    for mask in range(32):
        row = {mask: 1}
        for a in reversed(axes):
            row = axis_apply(row, a, False)
        row = axis_apply(row, i, True)
        table[mask] = tuple(row.items())
    return table


def flux(spin, i, omitted):
    table = flux_map(i, omitted)
    out = {}
    for mask, value in spin.items():
        for k, v in table[mask]:
            merge(out, k, value*v)
    return out


def routed(order, bary):
    den = sum(bary)
    shifts = [zero]
    for i in order:
        shifts.append(plus(shifts[-1], basis[i]))
    mean = tuple(sum(b*q[j] for b, q in zip(bary, shifts)) for j in range(5))
    return [minus(scale(den, q), mean) for q in shifts]


def chain(order, omitted, bary):
    nodes = routed(order, bary)
    base, slope = {31: 1}, {}
    for pos in range(5, -1, -1):
        slope_new = raising(slope, nodes[pos])
        for k, v in parity(base).items():
            merge(slope_new, k, v)
        base, slope = raising(base, nodes[pos]), slope_new
        if pos:
            i = order[pos-1]
            base = flux(base, i, omitted[i])
            slope = flux(slope, i, omitted[i])
    assert set(slope) <= {0}
    return slope.get(0, 0)


def exact_lift_read(order, omitted, bary, t):
    nodes = [scale(F(1, sum(bary)), a) for a in routed(order, bary)]
    legs = [basis[i] for i in order]
    dual = smoothing(legs, nodes)
    # For odd derivative at zero, any regular even continuation of the external marks gives
    # the same result. Transport each F=h^A by a shear with h=e_i.
    shifts = [minus(dual[j+1], dual[j]) for j in range(5)]
    def full_slash(spin, h, w, normal):
        result = raising(spin, h)
        for i, c in enumerate(w):
            if c:
                for k, v in axis_apply(spin, i, False).items():
                    merge(result, k, c*v)
        for k, v in parity(spin).items():
            merge(result, k, normal*v)
        return result
    spin = {31: 1}
    for pos in range(5, -1, -1):
        spin = full_slash(spin, nodes[pos], scale(t*t, dual[pos]), t)
        if pos:
            i = order[pos-1]
            for a in reversed([a for a in range(5) if a not in (i, omitted[i])]):
                spin = axis_apply(spin, a, False)
            spin = full_slash(spin, basis[i], scale(t*t, shifts[pos-1]), 0)
    return spin.get(0, 0)



def mixed_open(order, polarizations, bary, input_mask, t=None):
    """All physical flux slashes in the same Fock convention; optional lifted cut."""
    denominator = sum(bary)
    nodes = [scale(F(1, denominator), row) for row in routed(order, bary)]
    dual = smoothing([basis[i] for i in order], nodes) if t is not None else None
    def act(spin, h=zero, w=zero, n=0):
        out = raising(spin, h)
        for axis, c in enumerate(w):
            if c:
                for k, v in axis_apply(spin, axis, False).items():
                    merge(out, k, c*v)
        if n:
            for k, v in parity(spin).items():
                merge(out, k, n*v)
        return out
    def wave(spin, i, delta):
        for axis, up in reversed(polarizations[i]):
            if up and delta is not None:
                # Orthogonal null shear fixing all f's and sending e_i to e_i+t^2 delta.
                change = minus(scale(int(axis == i), delta), scale(delta[axis], basis[i]))
                spin = act(spin, basis[axis], scale(t*t, change))
            else:
                spin = axis_apply(spin, axis, up)
        return act(spin, basis[i], zero if delta is None else scale(t*t, delta))
    base, derivative = {input_mask: 1}, {}
    for pos in range(5, -1, -1):
        if dual is None:
            changed = raising(derivative, nodes[pos])
            for k, v in parity(base).items():
                merge(changed, k, v)
            derivative = changed
            base = raising(base, nodes[pos])
        else:
            base = act(base, nodes[pos], scale(t*t, dual[pos]), t)
        if pos:
            i = order[pos-1]
            delta = None if dual is None else minus(dual[pos], dual[pos-1])
            base = wave(base, i, delta)
            if dual is None:
                derivative = wave(derivative, i, delta)
    return derivative if dual is None else base


def mixed_control(rule):
    order = tuple(range(5))
    bary = (1, 2, 3, 4, 5, 6)
    # (axis, True) is e_axis, (axis, False) is f_axis; the order gives the blade sign.
    candidate = [
        ((2, False), (1, False), (3, False)),
        ((4, False), (2, False), (0, False)),
        ((1, False), (4, False), (0, True)),
        ((0, False), (2, False), (1, False)),
        ((2, False), (0, True), (1, True)),
    ]
    initial, output = 4, 3
    target = mixed_open(order, candidate, bary, initial)[output]
    samples = []
    for t in range(1, 15):
        up = mixed_open(order, candidate, bary, initial, F(t)).get(output, 0)
        down = mixed_open(order, candidate, bary, initial, F(-t)).get(output, 0)
        samples.append(F(up-down, 2*t))
    nodes = [F(t*t) for t in range(1, 15)]
    interpolated = sum(y*prod(-u/(x-u) for u in nodes if u != x) for y, x in zip(samples, nodes))
    assert target == interpolated == -F(491520, 16807)
    ordered = [sum(w*mixed_open(perm, candidate, point, initial).get(output, 0) for point, w in rule)
               for perm in itertools.permutations(order)]

    # Independent simplex integral via the order-five differences of a homogeneous
    # polynomial. Track all lower-degree lattice points needed for exact derivatives.
    @lru_cache(maxsize=None)
    def homogeneous(point):
        degree = sum(point)
        if not degree:
            return F(0)
        return degree**5 * mixed_open(tuple(range(5)), candidate, point, initial).get(output, 0)
    exact_sum = F(0)
    for labels in itertools.combinations_with_replacement(range(6), 5):
        alpha = tuple(labels.count(i) for i in range(6))
        for point in itertools.product(*(range(a+1) for a in alpha)):
            sign = (-1)**(5-sum(point))
            exact_sum += sign*prod(comb(a, k) for a, k in zip(alpha, point))*homogeneous(point)
    assert exact_sum/factorial(10) == ordered[0] == -F(128, 567)
    assert sum(ordered) == -F(128, 567)

    return {"polarizations": candidate, "spin_input_mask": initial,
            "spin_output_mask": output, "slope": str(target), "ordered_integral": str(ordered[0]),
            "sum_all_orders": str(sum(ordered)), "nonzero_orderings": sum(bool(v) for v in ordered),
            "interpolation_pairs": len(nodes)}


def run():
    rule = quadrature()
    order = tuple(range(5))
    omitted = (1, 2, 3, 4, 0)
    bary = (1, 2, 3, 4, 5, 6)
    target = F(chain(order, omitted, bary), sum(bary)**5)
    # Six internal slashes of degree <=2 plus five external F marks of degree <=2.
    # Hence the odd part divided by t is a polynomial in t^2 of degree <=10.
    values = []
    for t in range(1, 12):
        values.append((exact_lift_read(order, omitted, bary, F(t))-
                       exact_lift_read(order, omitted, bary, F(-t)))/(2*t))
    nodes = [F(t*t) for t in range(1, 12)]
    value = sum(v*prod(-u/(x-u) for u in nodes if u != x) for v, x in zip(values, nodes))
    assert value == target
    outputs = {}
    for omitted in [(1, 2, 3, 4, 0), (1, 0, 3, 4, 2), (1, 2, 1, 0, 3)]:
        ordered = []
        for order in itertools.permutations(range(5)):
            answer = sum(w*F(chain(order, omitted, point), sum(point)**5) for point, w in rule)
            ordered.append(answer)
        outputs[str(omitted)] = {"first_ordering": str(ordered[0]), "sum_all_orders": str(sum(ordered)),
                                 "nonzero_orderings": sum(bool(v) for v in ordered)}
    return {"all_lowered_smoothing_control": str(target), "mixed_flux": mixed_control(rule), "five_fluxes_before_Pauli_factors": outputs,
            "quadrature_nodes": len(rule)}


if __name__ == "__main__":
    for name, wanted in INPUTS.items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == wanted
    print(json.dumps({"sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      "inputs": INPUTS, "calculations": run()}, sort_keys=True, indent=2))
