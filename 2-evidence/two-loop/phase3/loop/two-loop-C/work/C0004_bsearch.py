"""C4.1b (track C): joint covariant search for (b2 + q-closed additions, b3) from {Q,b} = box at r^2 and r^3,
with Karlsson's b0, b1, b2 pieces (C0004_bghost) as columns, plus
  - D.N classes for b2 additions: eta^-3 L^(2) x (lambda-bilinear: 5- or 2-form) x (lambda g^(k) D), k <= 5, x (N^ij or N);
  - b3 classes: eta^-4 L^(3) x lambda^4 (two bilinears (5,5) | (2,2)) x ({N,N} or N^ij or N)   (C0004_b3search).
All contraction-count classes up to pair permutations (the L^(p) antisymmetrisation is applied explicitly).
Usage: python C0004_bsearch.py SEED  -> caches columns in C0004-bsearch-SEED.npz;  python C0004_bsearch.py solve S1 S2 ...
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *
import C0004_b3search as B3


def dn_classes():
    out = []
    for bdeg in (5, 2):
        for kd in range(0, 4):
            for nd in (2, 0):
                sizes = [2, 2, 2, bdeg, kd, nd]
                if sum(sizes) % 2:
                    continue
                seen = {}
                for p in B3.count_patterns(sizes):
                    best = None
                    for perm in itertools.permutations(range(3)):
                        mp = list(range(6))
                        for a, b in zip(range(3), perm): mp[a] = b
                        key = tuple(sorted(((min(mp[i], mp[j]), max(mp[i], mp[j])), c) for (i, j), c in p.items() if c))
                        if best is None or key < best: best = key
                    if best not in seen:
                        seen[best] = p
                for p in seen.values():
                    out.append((bdeg, kd, nd, p, B3.letters_for(p, sizes)))
    return out


def dn_piece(cand):
    bdeg, kd, nd, p, sp = cand

    def f(pt, m):
        terms = [(sp[0], m[0]), (sp[1], m[1]), (sp[2], m[2]), (sp[3], pt.V5 if bdeg == 5 else pt.Ll)]
        F = pt.F[kd]
        terms.append((sp[4] + 'X', F))
        terms.append((sp[5] + 'Z', pt.w) if nd == 2 else ('Z', pt.lam % P))
        return ein(terms, 'XZ')
    return f


def columns(seed):
    t0 = time.time()
    pt = Point(seed)
    assert pt.ok
    pt.F = {k: formvecs(pt.lam, k) for k in range(0, 6)}
    pt.LUl = lowered(pt.LU2, (0, 1))
    ke = pt.ke
    cols_r2A, cols_r2s, cols_r2N, cols_r3DN, cols_r3D, names = [], [], [], [], [], []

    def push(name, A2=None, N2=None, DN3=None, D3=None):
        z2 = np.zeros((32, 32), dtype=np.int64); z1 = np.zeros(32, dtype=np.int64)
        A2 = z2 if A2 is None else A2; N2 = z1 if N2 is None else N2
        DN3 = z2 if DN3 is None else DN3; D3 = z1 if D3 is None else D3
        names.append(name)
        cols_r2A.append(((A2 - A2.T) % P)[np.triu_indices(32, 1)])
        cols_r2s.append(int(np.sum(((A2 + A2.T) % P) * pt.CGk) % P))
        cols_r2N.append(N2); cols_r3DN.append(DN3.reshape(-1)); cols_r3D.append(D3)
    # Karlsson b1 (enter r^2 through {s,.}) -- b0 does not enter r^2, r^3
    push('b1a', A2=s_term(pt, b1a, 1, [0, 1]))
    for n, f in (('b1b', b1b), ('b1c1', b1c1), ('b1c2', b1c2)):
        push(n, N2=s_term(pt, f, 1, [0, 1]))
    # Karlsson b2 and D.N classes: r^2 via {q,.}, r^3 via {s,.}
    dn = [('b2a', b2a), ('b2b', b2b), ('b2c', b2c)] + [('dn%d' % i, dn_piece(c)) for i, c in enumerate(dn_classes())]
    for n, f in dn:
        R = c_term(pt, f, 2, [0, 1])
        push(n, A2=R, N2=(-ke.dot(R)) % P, DN3=s_term(pt, f, 2, [0, 1, 2]))
    print('dn done', len(dn), round(time.time() - t0, 1), flush=True)
    for i, c in enumerate(B3.build_candidates()):
        DN, DV = B3.c_term_ops(pt, c, [0, 1, 2])
        push('b3_%d' % i, DN3=DN, D3=DV)
        if i % 100 == 0:
            print(' b3', i, round(time.time() - t0, 1), flush=True)
    np.savez_compressed('C0004-bsearch-%d.npz' % seed, names=np.array(names), r2A=np.array(cols_r2A), r2s=np.array(cols_r2s),
                        r2N=np.array(cols_r2N), r3DN=np.array(cols_r3DN), r3D=np.array(cols_r3D))
    print('saved', seed, round(time.time() - t0, 1), flush=True)


def solve_from(seeds):
    blocks = []
    names = None
    for s in seeds:
        d = np.load('C0004-bsearch-%d.npz' % s)
        names = list(d['names'])
        for key in ('r2A', 'r2s', 'r2N', 'r3DN', 'r3D'):
            M = d[key]
            M = M.reshape(len(names), -1) if M.ndim > 1 else M.reshape(len(names), 1)
            blocks.append(M.T)                      # rows x columns
    A = np.vstack(blocks) % P
    A = A[np.any(A, axis=1)]
    # r^1 constraints (unique r^1 solution of C0004_bghost): b1b = b1c1 = b1c2 = b1a / 2
    extra = []
    for nm in ('b1b', 'b1c1', 'b1c2'):
        row = np.zeros(len(names), dtype=np.int64)
        row[names.index(nm)] = 1
        row[names.index('b1a')] = (-inv(2)) % P
        extra.append(row)
    A = np.vstack([A] + extra) % P
    print('rows', A.shape, flush=True)
    Mt = nmod_mat([list(map(int, r)) for r in A], P)
    R, rk = Mt.rref()
    piv = []
    for i in range(rk):
        for j in range(len(names)):
            if int(R[i, j]): piv.append(j); break
    free = [j for j in range(len(names)) if j not in piv]
    # solutions with the Karlsson b2a coefficient = 1/3 (b0 = 1 normalisation of C0004_bghost): need b1a column etc.
    sols = []
    for f in free:
        v = [0] * len(names); v[f] = 1
        for i, pj in enumerate(piv): v[pj] = (-int(R[i, f])) % P
        sols.append(v)
    ib1a = names.index('b1a')
    with_b1 = [v for v in sols if v[ib1a]]
    res = dict(prime=P, seeds=list(seeds), columns=len(names), rank=rk, null_dim=len(free),
               solutions_with_b1=len(with_b1))
    if with_b1:
        v = with_b1[0]; iv = inv(v[ib1a])
        sol = {names[j]: rat(v[j] * iv % P * (P - 1) % P) for j in range(len(names)) if v[j]}   # normalise b1a = -1
        res['first_solution_b1a_minus1'] = sol
        res['karlsson_b2_ratios'] = {k: sol.get(k) for k in ('b1b', 'b1c1', 'b1c2', 'b2a', 'b2b', 'b2c')}
    print(res, flush=True)
    json.dump(res, open('C0004-bsearch.json', 'w'), indent=1)
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'solve':
        solve_from([int(x) for x in sys.argv[2:]])
    else:
        columns(int(sys.argv[1]))
