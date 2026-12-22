"""
42_weight_six_contacts.py -- the supersymmetric four-point contacts of momentum degree 8 (relative weight six) and
their four-graviton components.

1. kernel of Q on C^0(D0 = 16), R-neutral sector: a basis of H^0.
2. the four-graviton component of a superfield tensor F is  prod_i (z_i . d/d eta_i) F  restricted to eta-degree one on
   each leg (the vector part is annihilated because eps^{ab} z_a z_b = 0).
3. comparison with the space of Bose-symmetric four-graviton contacts with eight derivatives of script 41
   (polynomials in <u_i u_j>, degree four in each u_i; dimension 4).
"""
import random
from ward4 import *

n, D0, r = 4, 16, 0
rng = random.Random(7)
ptabs = perm_tables(n)
B0 = []
for pat in canonical_patterns(n, n + r):
    b, nm = sym_basis(n, pat, None, D0, n + r, rng, ptabs)
    if b is not None:
        B0.append(b)
d0 = sum(b.nb for b in B0)
print("dim C^0(D0 = 16, R-neutral) =", d0)
Q = QOp(n)

pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
gmonos = []
for e in itertools.product(range(5), repeat=6):
    deg = [0] * 4
    for (i, j), x in zip(pairs, e):
        deg[i] += x; deg[j] += x
    if deg == [4, 4, 4, 4]:
        gmonos.append(e)


def graviton_monomials(pt):
    a = {(i, j): pt.chain(pt.u[i], [], pt.u[j]) for (i, j) in pairs}
    out = []
    for e in gmonos:
        v = 1
        for (i, j), x in zip(pairs, e):
            v = v * pow(a[(i, j)], x, P) % P
        out.append(v)
    return out


def graviton_component(pt, X):
    """prod_i (z_i . d/d eta_i) on the components of eta-degree pattern (1,1,1,1); X: (256, ncols)"""
    acc = np.zeros(X.shape[1], dtype=np.int64)
    for idx in itertools.product(range(2), repeat=n):
        mask = sum(1 << (2 * i + a) for i, a in enumerate(idx))
        w = 1
        for i, a in enumerate(idx):
            w = w * pt.zs[i][a] % P
        acc = (acc + w * X[mask]) % P
    return acc


def collect(npts):
    QE, GR, GM, GS = [], [], [], []
    for _ in range(npts):
        pt = Point(n, rng)
        M0, m0 = sym_eval(n, pt, B0, n + r, ptabs)
        X0 = embed(n, M0, m0)
        QE.append(Q.apply(pt, X0))
        GR.append(graviton_component(pt, X0))
        GM.append(graviton_monomials(pt))
        acc = [0] * len(gmonos)
        for sigma in itertools.permutations(range(n)):
            v = graviton_monomials(pt.permuted(sigma))
            acc = [(x + y) % P for x, y in zip(acc, v)]
        GS.append(acc)
    return np.vstack(QE), np.array(GR), np.array(GM, dtype=np.int64), np.array(GS, dtype=np.int64)


ok = True
prev = None
for npts in (24, 48):
    QE, GR, GM, GS = collect(npts)
    nz = np.nonzero(QE.any(axis=1))[0]
    K = nullspace_mod(QE[nz], P)                   # rows: kernel vectors of Q on C^0
    h0 = K.shape[0]
    Gk = (GR @ K.T.astype(object)) % P             # (points, h0): graviton components of the invariants
    Gk = np.array(Gk, dtype=np.int64)
    Gall = GR % P                                  # graviton components of all of C^0
    res = dict(h0=h0,
               rank_grav_of_invariants=rank_mod(Gk, P) if h0 else 0,
               rank_grav_of_C0=rank_mod(Gall, P),
               rank_monomials=rank_mod(GM, P),
               rank_bose=rank_mod(GS, P),
               rank_bose_with_invariants=rank_mod(np.hstack([GS, Gk]), P),
               rank_bose_with_C0=rank_mod(np.hstack([GS, Gall]), P))
    print("%d points:" % npts, res)
    if prev is not None:
        ok &= res == prev
    prev = res
print()
print("H^0 at momentum degree 8 (kernel of Q on C^0):", prev["h0"])
print("four-graviton components of all antisymmetric tensors in C^0: rank", prev["rank_grav_of_C0"],
      "; Bose-symmetric four-graviton contacts (script 41):", prev["rank_bose"])
print("four-graviton components of the supersymmetric contacts: rank", prev["rank_grav_of_invariants"])
print("they lie in the span of the Bose-symmetric contacts:", prev["rank_bose_with_invariants"] == prev["rank_bose"])
ok &= prev["h0"] == 3 and prev["rank_bose"] == 4 and prev["rank_monomials"] == 15
ok &= prev["rank_bose_with_invariants"] == prev["rank_bose"] and prev["rank_bose_with_C0"] == prev["rank_bose"]
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
