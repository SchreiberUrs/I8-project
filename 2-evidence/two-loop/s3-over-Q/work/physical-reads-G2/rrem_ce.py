"""FOLLOWUP-004 item 6b: CE exclusion of the repeated-target orbits (own delta_V, random rational fields).
Cochain type (1 form; 4 vectors): c_O(F; V1..V4) = det(a, k1..k4) * sum_{phi in O} prod_i x_i.k_phi(i).
delta_V as the vector bracket [V_i,V_j] = ((x_i.k_j) x_j - (x_j.k_i) x_i, k_i+k_j) with sign (-1)^(i+j-1) (merged first),
and the form action a' = (x_j.k_F) a - s_mod (x_j.a) k_F with sign (-1)^j; s_mod = +1 (B's module) or -1 (control)."""
from fractions import Fraction as F
from itertools import product, permutations
import random
def dot(u, v): return sum(a*b for a, b in zip(u, v))
def det(M):
    n = len(M); tot = 0
    for perm in permutations(range(n)):
        s = 1
        for a in range(n):
            for b in range(a+1, n):
                if perm[a] > perm[b]: s = -s
        pr = 1
        for i in range(n): pr *= M[i][perm[i]]
        tot += s*pr
    return tot
maps = [phi for phi in product(range(4), repeat=4) if all(phi[i] != i for i in range(4))]
orbits = []; seen = set()
for phi in maps:
    if phi in seen: continue
    orb = set()
    for pi in permutations(range(4)):
        inv = [0]*4
        for a in range(4): inv[pi[a]] = a
        orb.add(tuple(pi[phi[inv[b]]] for b in range(4)))
    seen |= orb; orbits.append(sorted(orb))
kinds = ['perm' if len(set(o[0])) == 4 else 'repeat' for o in orbits]
print('orbits of fixed-point-free maps:', len(orbits), [(len(o), k) for o, k in zip(orbits, kinds)])
def c_orbit(O, kF, a, ks, xs):
    d = det([a] + ks)            # det(a, k1..k4) as rows
    s = 0
    for phi in O:
        pr = 1
        for i in range(4): pr *= dot(xs[i], ks[phi[i]])
        s += pr
    return d*s
def deltaV(O, cfg, smod):
    kF, a, ks, xs = cfg; m = 5; tot = 0
    for i in range(m):
        for j in range(i+1, m):
            xm = [dot(xs[i], ks[j])*u - dot(xs[j], ks[i])*w for u, w in zip(xs[j], xs[i])]
            km = [u+w for u, w in zip(ks[i], ks[j])]
            rest = [q for q in range(m) if q not in (i, j)]
            tot += (-1)**(i+j-1) * c_orbit(O, kF, a, [km]+[ks[q] for q in rest], [xm]+[xs[q] for q in rest])
    for j in range(m):
        am = [dot(xs[j], kF)*u - smod*dot(xs[j], a)*w for u, w in zip(a, kF)]
        km = [u+w for u, w in zip(kF, ks[j])]
        rest = [q for q in range(m) if q != j]
        tot += (-1)**j * c_orbit(O, km, am, [ks[q] for q in rest], [xs[q] for q in rest])
    return tot
def rand_cfg(rng):
    ks = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(5)]
    kF = [-sum(k[c] for k in ks) for c in range(5)]
    xs = []
    for k in ks:                 # random x with x.k = 0
        while True:
            x = [rng.randint(-3, 3) for _ in range(5)]
            piv = next((c for c in range(5) if k[c]), None)
            if piv is None: break
            x[piv] = 0; r = dot(x, k); x = [F(v) for v in x]; x[piv] = F(-r, k[piv]); break
        xs.append(x)
    a = [rng.randint(-3, 3) for _ in range(5)]
    return kF, a, ks, xs
def rank(M):
    M = [list(r) for r in M]; r = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]/M[r][c]; M[i] = [u - f*v for u, v in zip(M[i], M[r])]
        r += 1
    return r
for smod in (1, -1):
    rng = random.Random(2711)
    rows = [[deltaV(O, cfg, smod) for O in orbits] for cfg in (rand_cfg(rng) for _ in range(12))]
    zero_cols = [k for k, col in zip(kinds, zip(*rows)) if not any(col)]
    rep = [list(col) for k, col in zip(kinds, zip(*rows)) if k == 'repeat']
    perm_closed = all(not any(col) for k, col in zip(kinds, zip(*rows)) if k == 'perm')
    print('module sign %+d: permutation-orbit columns identically zero: %s; rank of the 4 repeated-target columns: %d; rank of all 6: %d'
          % (smod, perm_closed, rank([list(r) for r in zip(*rep)]) if rep else 0, rank(rows)))
# control: B's c5 one-form block det(a,k) det(x.k) is the combination T22 - T4 at the symbol level
