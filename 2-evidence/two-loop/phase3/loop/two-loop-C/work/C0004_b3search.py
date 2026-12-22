"""C4.1b (track C): complete covariant search for the r^3 part of the b-ghost, given Karlsson's b0, b1, b2 (verified
at r^1, r^2 by C0004_bghost.py, coefficients fitted there), from {q, b3} + {s, b2} = 0.

b3 ansatz: eta^-4 L^(3) (4 pairs, antisymmetrised) x lambda^4 (two bilinears, (5,5) | (2,2)) x {N, N} (second order) or
x N (first order; N^ij or scalar N); all contraction-count classes (pair permutations and symmetric swaps removed).
{q, c {Na,Nb}} = c [2 (wa.D) Nb + 2 (wb.D) Na + (Na wb + Nb wa).D],  {q, c N} = c (w.D)   (c odd).
Rows: the D.N matrix (1024) and the D-only vector (32) of the r^3 identity at generic points, mod a 20-bit prime.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *

def count_patterns(sizes):
    n = len(sizes); pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    res = []
    def rec(idx, rem, cur):
        if idx == len(pairs):
            if all(r == 0 for r in rem): res.append(dict(cur))
            return
        i, j = pairs[idx]
        for c in range(0, min(rem[i], rem[j]) + 1):
            rem[i] -= c; rem[j] -= c; cur[(i, j)] = c
            rec(idx + 1, rem, cur)
            rem[i] += c; rem[j] += c
        cur.pop((i, j), None)
    rec(0, list(sizes), {})
    return res


def canon(pat, n, swaps):
    best = None
    for perm in itertools.permutations(range(4)):
        for sw in swaps:
            mp = list(range(n))
            for a, b in zip(range(4), perm): mp[a] = b
            for a, b in sw: mp[a], mp[b] = mp[b], mp[a]
            key = tuple(sorted(((min(mp[i], mp[j]), max(mp[i], mp[j])), c) for (i, j), c in pat.items() if c))
            if best is None or key < best: best = key
    return best


def classes(sizes, swaps):
    seen = {}
    for p in count_patterns(sizes):
        if any(p.get((i, i + 0), 0) for i in range(0)):
            pass
        c = canon(p, len(sizes), swaps)
        if c not in seen:
            seen[c] = p
    return list(seen.values())


def letters_for(pattern, sizes):
    """assign index letters to each object's index slots according to the count pattern."""
    it = iter(LET)
    specs = [[] for _ in sizes]
    for (i, j), c in sorted(pattern.items()):
        for _ in range(c):
            L = next(it)
            specs[i].append(L); specs[j].append(L)
    return [''.join(s) for s in specs]


def build_candidates():
    cands = []
    for ba, bb in ((5, 5), (2, 2)):
        sizes = [2, 2, 2, 2, ba, bb, 2, 2]
        swaps = [[], [(6, 7)]] + ([[(4, 5)], [(4, 5), (6, 7)]] if ba == bb else [])
        for p in classes(sizes, swaps):
            # within-pair contraction (pair i with itself) is impossible by construction (no diagonal)
            cands.append(('NN', ba, bb, 0, p, letters_for(p, sizes)))
        for nd in (2, 0):
            sizes = [2, 2, 2, 2, ba, bb] + ([nd] if nd else [])
            if sum(sizes) % 2: continue
            swaps = [[]] + ([[(4, 5)]] if ba == bb else [])
            for p in classes(sizes, swaps):
                cands.append(('N', ba, bb, nd, p, letters_for(p, sizes)))
    return cands


def bilin_obj(pt, b):
    return pt.V5 if b == 5 else pt.Ll


def cand_ops(pt, cand, posmats):
    """returns (DN matrix 32x32, D-only vector 32) of {q, c O} for coefficient tensor from posmats (4 pair objects)."""
    kind, ba, bb, nd, p, sp = cand
    base = [(sp[i], posmats[i]) for i in range(4)] + [(sp[4], bilin_obj(pt, ba)), (sp[5], bilin_obj(pt, bb))]
    if kind == 'NN':
        S = ein(base + [(sp[6] + 'Y', pt.wl), (sp[7] + 'Z', pt.wl)], 'YZ')
        # D-only: Na acting on wb(lambda): LUl[kb...] . wa
        v1 = ein(base + [(sp[6] + 'Y', pt.wl), (sp[7] + 'ZY', pt.LUl)], 'Z')
        v2 = ein(base + [(sp[7] + 'Y', pt.wl), (sp[6] + 'ZY', pt.LUl)], 'Z')
        return 2 * (S + S.T) % P, (v1 + v2) % P
    nvec = (sp[6] + 'Z', pt.wl) if nd == 2 else ('Z', pt.lam % P)
    v = ein(base + [nvec], 'Z')
    return np.zeros((32, 32), dtype=np.int64), v


def c_term_ops(pt, cand, slots):
    e = pow(pt.ie, 4, P)
    DN = 0; DV = 0
    for perm_s in itertools.permutations(range(len(slots))):
        sg_s = SF.psign(list(perm_s))
        sl = [slots[i] for i in perm_s]
        mats = [pt.Ml] + [pt.Pl[t] for t in sl]
        for perm in itertools.permutations(range(4)):
            pos = [None] * 4
            for i in range(4): pos[perm[i]] = mats[i]
            sg = sg_s * SF.psign(list(perm))
            a, b = cand_ops(pt, cand, pos)
            DN = (DN + sg * a) % P; DV = (DV + sg * b) % P
    return DN * e % P, DV * e % P


B2FIT = {'b2a': inv(3), 'b2b': inv(3), 'b2c': inv(3)}     # from C0004_bghost (b0 = 1)


def target(pt):
    DN = np.zeros((32, 32), dtype=np.int64)
    for n, f in (('b2a', b2a), ('b2b', b2b), ('b2c', b2c)):
        DN = (DN + B2FIT[n] * s_term(pt, f, 2, [0, 1, 2])) % P
    return DN


if __name__ == '__main__':
    t0 = time.time()
    cands = build_candidates()
    print('candidates', len(cands), flush=True)
    rows = []
    npts = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    used = 0
    for seed in range(1, 10):
        if used >= npts: break
        pt = Point(seed)
        if not pt.ok: continue
        used += 1
        pt.LUl = lowered(pt.LU2, (0, 1))
        tg = target(pt)
        cols = []
        for ci, c in enumerate(cands):
            cols.append(c_term_ops(pt, c, [0, 1, 2]))
            if ci % 50 == 0: print(' cand', ci, round(time.time() - t0, 1), flush=True)
        for a in range(32):
            for b in range(32):
                r = [int(c[0][a, b]) for c in cols] + [int(tg[a, b])]
                if any(r): rows.append(r)
        for x in range(32):
            r = [int(c[1][x]) for c in cols] + [0]
            if any(r): rows.append(r)
        print('point', seed, 'rows', len(rows), round(time.time() - t0, 1), flush=True)
    A = nmod_mat([r[:-1] for r in rows], P); Ab = nmod_mat(rows, P)
    rkA, rkAb = A.rank(), Ab.rank()
    out = dict(prime=P, candidates=len(cands), points=used, rank_candidates=rkA, rank_with_target=rkAb,
               b3_exists_in_span=rkA == rkAb)
    print(out, flush=True)
    json.dump(out, open('C0004-b3search.json', 'w'), indent=1)
