"""C11.1 (track C): Jacobian of a coordinate (group-orbit) chart of the conjugate pure-spinor cone near the conjugate
Cartan point, relative to the flat measure used in C0011_contour/C0011_sorders.
Chart: (g, s) -> g . lbar(s), g = exp(sum c_i X_i) for 22 fixed random elements X_i of spin(11) + scaling, lbar(s) = e31
+ s e24.  Frame at s: {X_i lbar(s)} (22) and d lbar/ds = e24.  J(s) = det[frame(s) | N_1..N_9] (N fixed, as in the
flat measure); its order at s = 0 is the power of s converting the flat r-Berezin into the coordinate-flat [dlbar][dr].
Also checked: frame(s) spans R_lbar(s) = {r : lbar g^a r = 0} for s != 0."""
import os as _os, sys, json, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
from C0004_bghost import P, G, C
from C0011_contour import ratfit, nullspace
import C0008_localized as L

e = np.eye(32, dtype=np.int64)
gens = [np.eye(32, dtype=np.int64)] + [(G[a].dot(G[b])) % P for a, b in itertools.combinations(range(11), 2)]
res = {}
for seed in (1, 2, 3):
    rng = np.random.default_rng(seed)
    Xs = [sum(int(c) * g for c, g in zip(rng.integers(0, P, len(gens)), gens)) % P for _ in range(22)]
    er = np.random.default_rng(99)
    _ = [er.integers(0, P, 32) for _ in range(19)]
    N = [er.integers(0, P, 32) for _ in range(9)]
    ss = list(range(1, 30))
    vals, span_ok = [], True
    for s in ss:
        lb = (e[31] + s * e[24]) % P
        fr = [X.dot(lb) % P for X in Xs] + [e[24]]
        vals.append(int(nmod_mat([[int(v[i]) for v in fr + N] for i in range(32)], P).det()))
        if s <= 3:
            rows = [[int(x) for x in (lb.astype(object).dot(C.astype(object)).dot(G[a].astype(object)) % P)] for a in range(11)]
            Rm = nmod_mat(rows, P)
            # frame vectors must lie in R_lbar(s) (tangent space of the cone = R_lbar)
            ok = all(not np.any(np.array([[int(x) for x in r] for r in rows], dtype=object).dot(np.array(v, dtype=object)) % P) for v in fr)
            span_ok = span_ok and ok
    res[seed] = dict(fit=ratfit(ss, vals), frame_in_R=span_ok)
    print(seed, res[seed], flush=True)
json.dump(dict(prime=P, results={str(k): v for k, v in res.items()}), open('C0011-jacobian%s.json' % L.H.SUF, 'w'), indent=1)
