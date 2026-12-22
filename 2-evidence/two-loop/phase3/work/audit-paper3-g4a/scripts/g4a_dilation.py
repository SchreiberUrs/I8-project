"""G4a audit: independent dilation test of the published 258 symmetric contact recipes.

Own driver; reuses only the published recipe primitives (positions, exterior_indices, perm_indices, emap)
from work/two-loop/chi9-seven/work/source, exactly as REBUILD-SYMMETRIC-CONTACTS.py does.
Different frame (default 18002) and different dilation (default 3) from B's B11_homogeneity (18001, 2).
Mass determinants by own exact Bareiss elimination (no flint).
Usage: python3 g4a_dilation.py <I8-workspace root> <frame seed> <factor> <first column> <last column> <out.json>
"""
import sys, json, time
from pathlib import Path
from itertools import combinations, product
import numpy as np
ROOT = Path(sys.argv[1]); seed = int(sys.argv[2]); lam = int(sys.argv[3]); c0, c1 = int(sys.argv[4]), int(sys.argv[5]); OUT = Path(sys.argv[6])
CHI = ROOT / 'work/two-loop/chi9-seven'
sys.path[:0] = [str(CHI / 'work/source')]
t0 = time.time()
import seven_gram_full_symmetric as S
from seven_gram_crossed_cartan import exterior_indices
from seven_fiveplane_boundary import emap
sys.set_int_max_str_digits(1000000)
O = np.array(S.K.J4, dtype=object)
patterns = json.loads((CHI / 'SYMMETRIC-CONTACT-BLOCK.json').read_text())['patterns']

def det_int(M):
    M = [list(map(int, r)) for r in M]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k]), None)
            if sw is None: return 0
            M[k], M[sw] = M[sw], M[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[-1][-1]

def exterior(Z):
    prev = np.zeros(1 << 14, dtype=object); prev[0] = 1
    for hh, row in enumerate(Z, 1):
        comb, masks, sub = exterior_indices(hh); curr = np.zeros_like(prev); signs = (-1) ** np.arange(hh - 1, -1, -1)
        curr[masks] = (prev[sub] * row[comb] * signs).sum(axis=1); prev = curr
    return prev

def tensor(L, Z, e, f):
    minors = exterior(Z); res = np.zeros((len(S.pm), 4, 4), dtype=object)
    for s, t, u in product(range(2), repeat=3):
        ix, jx, sign, x, y = S.positions(s, t, u, e, f)
        v = minors[ix] * minors[jx] * sign
        res += L[:, x].T[:, :, None] * L[:, y].T[:, None, :] * v[:, None, None]
    return res

def evaluate(L, Z, W, pats):
    X = tensor(L, Z, 4, 5); Y = tensor(L, W, 4, 5); dX = O @ X @ O.T; dY = O @ Y @ O.T
    masses = [det_int(L[:, [2*a, 2*a+1, 2*b, 2*b+1]]) for a, b in combinations(range(7), 2)]
    mass = np.array(masses, dtype=object)[emap]; perms = S.perm_indices(); dots = {}; vals = []
    for e, f, seq, w in pats:
        key = tuple(seq)
        if key not in dots:
            q = perms(seq); dots[key] = (X * dY[q] + Y * dX[q]).sum(axis=(1, 2))
        vals.append(int((dots[key] * mass[:, w[0]] * mass[:, w[1]]).sum()))
    return vals

fr = json.loads((CHI / 'work/symmetric-contact-block' / f'frame-{seed}.json').read_text())
L = np.array(fr['L'], dtype=object); Z = np.array(fr['Z'], dtype=object); W = np.array(fr['W'], dtype=object)
pats = patterns[c0:c1]
v1 = evaluate(L, Z, W, pats)
published = [int(x) for x in fr['row']][c0:c1]
Ls = lam * L; Zs = np.vstack((Ls, Z[-1])); Ws = np.vstack((Ls, W[-1]))
v2 = evaluate(Ls, Zs, Ws, pats)
ratios = sorted({(b // a if a and b % a == 0 else None) for a, b in zip(v1, v2) if a})
out = dict(frame=seed, factor=lam, columns=[c0, c1], matches_published=(v1 == published), nonzero=sum(1 for a in v1 if a),
           ratios=[str(r) for r in ratios], is_factor_pow28=(ratios == [lam ** 28]), factor_pow24=str(lam ** 24), seconds=time.time() - t0)
OUT.write_text(json.dumps(out, indent=1)); print(json.dumps(out))
