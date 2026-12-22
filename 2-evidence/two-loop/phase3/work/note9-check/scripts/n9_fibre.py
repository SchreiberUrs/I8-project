"""NOTE-9 check, fibre level (independent code; uses only B's/archive's *conventions*:
chiral_basis + theta_read for the six-plane chiral product, E.higher for B_hi, E.head for
angular-two target masks).

Builds the full Sp6 label module of the chiral 211 ('hook') and 220 ('square') tensors in
Lambda(12) by explicit lowering, forms all symmetrized chiral products at every pair of label
weights, and applies B_hi.  Reports which weight pairs are annihilated.
"""
import os
import sys, json, itertools
import numpy as np
sys.path.insert(0, os.environ.get('N9_BWORK','<private-archive>/n9/bwork'))
sys.path.insert(0, os.environ.get('N9_ARCH','<private-archive>/n9/arch/research/work'))
from seven_gram_chiral_recoupling import chiral_basis, theta_read
import B5_fourspan_extreme as E
P = 1009

def sgn_below(m, j):
    return -1 if (m & ((1 << j) - 1)).bit_count() % 2 else 1

def move12(m, a, b):
    """e_a iota_b on a 12-bit mask (ascending canonical order). returns (mask, sign) or None"""
    if not (m >> b) & 1:
        return None
    k = m ^ (1 << b)
    if a != b and (k >> a) & 1:
        return None
    s = sgn_below(m, b)
    s *= sgn_below(k, a)
    return k | (1 << a), s

# Sp6 lowering generators on E = J+J* (rows 0..5, J* row h+3 dual to J row h), bit 2h+s
def gen_ops():
    ops = []
    for i in (0, 1):  # GL3 simple lowering E_{i+1,i}; dual action on J*
        op = []
        for s in (0, 1):
            op.append((2 * (i + 1) + s, 2 * i + s, 1))
            op.append((2 * (i + 3) + s, 2 * (i + 4) + s, -1))
        ops.append(op)
    ops.append([(2 * 5 + s, 2 * 2 + s, 1) for s in (0, 1)])  # long root lowering e_2 -> e_5
    return ops
OPS = gen_ops()
RAISE = [[(b, a, c) for (a, b, c) in op] for op in OPS]

def apply(op, vec):
    out = np.zeros_like(vec)
    for m in np.flatnonzero(np.any(vec, axis=0)):
        for a, b, c in op:
            r = move12(int(m), a, b)
            if r:
                k, s = r
                out[:, k] = (out[:, k] + c * s * vec[:, m]) % P
    return out

def weight12(m):
    w = [0, 0, 0]
    for h in range(6):
        for s in (0, 1):
            if (m >> (2 * h + s)) & 1:
                if h < 3: w[h] += 1
                else: w[h - 3] -= 1
    return tuple(w)

def module(kind):
    V, H = chiral_basis(kind)
    V = V % P
    hw = weight12(int(np.flatnonzero(V[0])[0]))
    # check highest: all raising kill V
    for op in RAISE:
        assert not np.any(apply(op, V)), ('not highest', kind)
    basis = {hw: [V]}
    flat = {hw: [V.reshape(-1)]}
    queue = [(hw, V)]
    while queue:
        w, vec = queue.pop(0)
        for i, op in enumerate(OPS):
            out = apply(op, vec)
            if not np.any(out):
                continue
            ww = weight12(int(np.flatnonzero(np.any(out, axis=0))[0]))
            mats = flat.setdefault(ww, [])
            M = np.array(mats + [out.reshape(-1)], dtype=np.int64) % P
            if np.linalg.matrix_rank(M.astype(float)) > len(mats):  # quick test, confirmed below
                # exact modular rank check
                if modrank(M) > len(mats):
                    mats.append(out.reshape(-1)); basis.setdefault(ww, []).append(out)
                    queue.append((ww, out))
    return V, H, hw, basis

def modrank(M):
    A = np.array(M, dtype=np.int64) % P
    r = 0; rows, cols = A.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c]:
                piv = i; break
        if piv is None: continue
        A[[r, piv]] = A[[piv, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, P) % P
        nz = np.flatnonzero(A[:, c]); nz = nz[nz != r]
        if len(nz): A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % P
        r += 1
        if r == rows: break
    return r

def targets(a, b, kmax=2):
    """target masks reachable from (L in supp a, R in supp b) with angular-two occupancy (k+2,k+2,k,k), k<=kmax"""
    sa = [int(m) for m in np.flatnonzero(np.any(a, axis=0))]
    sb = [int(m) for m in np.flatnonzero(np.any(b, axis=0))]
    out = set()
    for L in sa:
        for R in sb:
            base = 0; free = [[], []]; both = [0, 0]; none = [0, 0]
            for r in range(12):
                h, s = divmod(r, 2)
                A = 4 * h + 2 * s; B = 4 * ((h + 3) % 6) + 2 * s + 1
                l, y = (L >> r) & 1, (R >> r) & 1
                if (l, y) == (0, 0): base |= 1 << B; none[s] += 1
                elif (l, y) == (1, 1): base |= 1 << A; both[s] += 1
                else: free[s].append((1 << A) | (1 << B))
            if both[0] != none[0] or both[1] != none[1]:
                continue
            for k in range(kmax + 1):
                n0 = k + 2 - both[0]; n1 = k - both[1]
                if not (0 <= n0 <= len(free[0]) and 0 <= n1 <= len(free[1])): continue
                for c0 in itertools.combinations(free[0], n0):
                    for c1 in itertools.combinations(free[1], n1):
                        out.add(base | sum(c0) | sum(c1))
    return out

from seven_gram_chiral_recoupling import read_pattern

def _pair_matrix(a, b, H):
    sa = np.flatnonzero(np.any(a, axis=0)); sb = np.flatnonzero(np.any(b, axis=0))
    M = (a[:, sa].T @ H % P) @ b[:, sb] % P
    ia = np.full(4096, -1, dtype=np.int64); ia[sa] = np.arange(len(sa))
    ib = np.full(4096, -1, dtype=np.int64); ib[sb] = np.arange(len(sb))
    return M, ia, ib

def _read(m, PM):
    M, ia, ib = PM
    ls, rs, coeff = read_pattern(m)
    x = ia[ls]; y = ib[rs]; ok = (x >= 0) & (y >= 0)
    if not ok.any(): return 0
    return int(coeff[ok] @ M[x[ok], y[ok]] % P)

def product(a, b, H, w):
    cols = {}
    A = _pair_matrix(a, b, H); B = _pair_matrix(b, a, H)
    for m in targets(a, b) | targets(b, a):
        v = (_read(m, A) + _read(m, B)) % P
        if v: cols[m] = v
    return cols

if __name__ == '__main__':
    kind = sys.argv[1] if len(sys.argv) > 1 else 'hook'
    V, H, hw, basis = module(kind)
    dims = {w: len(v) for w, v in basis.items()}
    print(kind, 'highest', hw, 'module dim', sum(dims.values()), 'weights', len(dims), flush=True)
    items = [(w, i, v) for w, vs in basis.items() for i, v in enumerate(vs)]
    res = []
    bad = 0; tot = 0
    for x in range(len(items)):
        for y in range(x, len(items)):
            wa, ia, a = items[x]; wb, ib, b = items[y]
            w = tuple(p + q for p, q in zip(wa, wb))
            cols = product(a, b, H, w)
            if not cols: continue
            tot += 1
            out = E.higher(cols)
            if out:
                bad += 1
            res.append([list(wa), ia, list(wb), ib, list(w), len(cols), len(out), sum(wa) - sum(wb)])
    print('nonzero products', tot, 'with B_hi != 0:', bad, flush=True)
    json.dump(dict(kind=kind, dims={str(k): v for k, v in dims.items()}, rows=res),
              open(f'fibre_{kind}.json', 'w'))
