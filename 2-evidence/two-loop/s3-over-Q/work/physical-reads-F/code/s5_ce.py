"""Stage 8 §5 CE exclusion, own implementation: six orbit symbols S_f = det(a,k1..k4) * sum_{g in orbit f} prod_i (y_i.k_g(i))
on the one-form/four-vector sector; CE differential with the vector Lie bracket and the Lie-derivative action on the
one-form slot (dual module), on random divergence-free plane waves in five holomorphic dimensions."""
import random
from itertools import product, permutations, combinations
from fractions import Fraction as Fr
import sympy as sp
maps = [g for g in product(range(4), repeat=4) if all(g[i] != i for i in range(4))]
orbits = []; seen = set()
for g in maps:
    if g in seen: continue
    orb = set()
    for s in permutations(range(4)):
        inv = [0] * 4
        for i in range(4): inv[s[i]] = i
        orb.add(tuple(s[g[inv[i]]] for i in range(4)))
    seen |= orb; orbits.append(sorted(orb))
isperm = [len(set(o[0])) == 4 for o in orbits]
print('orbits:', len(orbits), 'sizes', [len(o) for o in orbits], 'permutation orbits', isperm)
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
def det5(rows): return sp.Matrix(rows).det()
def S(f, legs, form):
    (a, q) = form; ks = [k for _, k in legs]; ys = [y for y, _ in legs]
    d = det5([a] + ks)
    if d == 0: return 0
    return d * sum(sp.prod([dot(ys[i], ks[g[i]]) for i in range(4)]) for g in orbits[f])
def bracket(x, h, y, k):
    return [dot(x, k) * yi - dot(y, h) * xi for xi, yi in zip(x, y)], [hi + ki for hi, ki in zip(h, k)]
def lie_form(x, h, a, p):
    # L_x (a e^p) = (x.p) a + (a.x) h  (one-form modulo multiples of its momentum)
    return [dot(x, p) * ai + dot(a, x) * hi for ai, hi in zip(a, h)], [pi + hi for pi, hi in zip(p, h)]
def delta(f, vecs, form, sgn):
    tot = 0; n = len(vecs)
    for i, j in combinations(range(n), 2):
        m = bracket(*vecs[i], *vecs[j])
        rest = [vecs[r] for r in range(n) if r not in (i, j)]
        tot += (-1) ** (i + j) * S(f, [m] + rest, form)
    for i in range(n):
        rest = [vecs[r] for r in range(n) if r != i]
        tot += sgn * (-1) ** i * S(f, rest, lie_form(*vecs[i], *form))
    return tot
random.seed(31)
def rnd_cfg():
    vecs = []
    for _ in range(5):
        h = [random.randint(-2, 2) for _ in range(5)]
        while not any(h): h = [random.randint(-2, 2) for _ in range(5)]
        k0 = next(c for c in range(5) if h[c])
        x = [random.randint(-2, 2) for _ in range(5)]; s = sum(x[c] * h[c] for c in range(5) if c != k0)
        x = [v * h[k0] for v in x]; x[k0] = -sum(x[c] * h[c] for c in range(5) if c != k0) // h[k0]
        assert dot(x, h) == 0; vecs.append((x, h))
    p = [-sum(v[1][c] for v in vecs) for c in range(5)]
    a = [random.randint(-2, 2) for _ in range(5)]
    return vecs, (a, p)
cfgs = [rnd_cfg() for _ in range(8)]
for sgn in (1, -1):
    M = sp.Matrix([[delta(f, v, fm, sgn) for f in range(6)] for v, fm in cfgs])
    perm_cols_zero = all(all(M[r, c] == 0 for r in range(M.rows)) for c in range(6) if isperm[c])
    other = M[:, [c for c in range(6) if not isperm[c]]]
    print('relative sign %+d of the module term: permutation columns vanish: %s; rank of the 4 repeated-target columns: %d; rank of all 6: %d'
          % (sgn, perm_cols_zero, other.rank(), M.rank()), flush=True)
