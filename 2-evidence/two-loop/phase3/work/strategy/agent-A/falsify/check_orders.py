"""Check the BV coefficient identities in the suspended free word algebra."""
from collections import Counter
from itertools import product
import json

def collect(terms):
    values = Counter()
    for word, value in terms:
        values[word] += value
    return {w: c for w, c in sorted(values.items()) if c}

def mul(a, b):
    return collect((x + y, u * v) for x, u in a.items() for y, v in b.items())

def sum_poly(a, b, sign=1):
    return collect(list(a.items()) + [(w, sign * c) for w, c in b.items()])

def bracket(a, b, p, q):
    return sum_poly(mul(a, b), mul(b, a), -((-1) ** (p * q)))

def differential(a):
    # Both x=S1 and y=S2 are odd after parity suspension. d(y)=-xx.
    return collect((w[:i] + 'xx' + w[i + 1:], -c * (-1) ** i)
                   for w, c in a.items() for i, t in enumerate(w) if t == 'y')

x, y = {'x': 1}, {'y': 1}
o = bracket(x, y, 1, 1)
c = mul(y, y)
assert not differential(o)
assert not sum_poly(differential(c), bracket(x, o, 1, 0))
assert not sum_poly(bracket(x, c, 1, 0), bracket(y, o, 1, 0))
assert not bracket(y, c, 1, 0)
data = []
for n in (4, 5, 6):
    tensor_legs = 2 * n + 3
    layers = [(l, m) for l, m in product(range(5), range(n + 1)) if 9 * l + 6 * m == 6 * n]
    topologies = []
    for loops, insertions in layers:
        if loops == 0:
            continue
        for e in (tensor_legs, tensor_legs + 1):
            cubic = e + 2 * loops - 2 - 2 * insertions
            vertices = cubic + insertions
            internal = vertices + loops - 1
            assert cubic >= 0 and 3 * cubic + 4 * insertions == 2 * internal + e
            topologies.append(dict(external=e, loops=loops, quartic=insertions,
                                   cubic=cubic, internal=internal))
    data.append(dict(order=n, normalized_degree=2 + 6*n, sectors=layers, incidences=topologies))
print(json.dumps(dict(identities_verified=4, orders=data), indent=2))
