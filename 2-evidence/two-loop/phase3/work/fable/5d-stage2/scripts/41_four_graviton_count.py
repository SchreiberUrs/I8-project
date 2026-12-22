# sanity check: number of independent on-shell four-graviton contacts with eight derivatives in D = 5
# (polynomials in <u_i u_j> of degree 4 in each u_i, Bose symmetric), compared with script 03 of the first package
from onshell4 import *
import itertools
rng = random.Random(2)
n = 4
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
monos = []
for e in itertools.product(range(5), repeat=6):
    deg = [0] * 4
    for (i, j), x in zip(pairs, e):
        deg[i] += x; deg[j] += x
    if deg == [4, 4, 4, 4]:
        monos.append(e)
print("monomials in the six brackets with degree 4 in each u_i:", len(monos))
rows_u, rows_s = [], []
for _ in range(60):
    pt = Point(n, rng)
    def val(p):
        a = {(i, j): pt.chain(p.u[i], [], p.u[j]) for (i, j) in pairs}
        out = []
        for e in monos:
            v = 1
            for (i, j), x in zip(pairs, e):
                v = v * pow(a[(i, j)], x, P) % P
            out.append(v)
        return out
    rows_u.append(val(pt))
    acc = [0] * len(monos)
    for sigma in itertools.permutations(range(4)):
        v = val(pt.permuted(sigma))
        acc = [(x + y) % P for x, y in zip(acc, v)]
    rows_s.append(acc)
ru, rs = rank_mod(np.array(rows_u)), rank_mod(np.array(rows_s))
print("independent as functions (labelled gravitons):", ru)
print("independent Bose-symmetric combinations:", rs)
print("ALL CHECKS PASSED" if (len(monos), ru, rs) == (15, 15, 4) else "SOME CHECK FAILED")
