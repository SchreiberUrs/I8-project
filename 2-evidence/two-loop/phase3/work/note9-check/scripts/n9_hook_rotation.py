"""NOTE-9 check: rotation test B_hi on the leading angular-two fibre tensor of genuine
pure chiral-hook correction columns (B5-raw-six-211.json, the 204 initial hook columns),
evaluated at split conserved four-span frames (the frames used by B's rotation rows).

Construction (independent code; conventions taken from B/archive):
  * chiral fibre module: n9_fibre.module('hook')  (70-dim Sp6 module x 10 flavour copies in Lambda(12))
  * label tensor of a chiral template at label slot (3,1)-mask: augmented 7-row / 5-row minors with the
    split four-span physical rows (0,1,13,12) and label rows J=(2,3,4), J*=(9,10,11) of the 14x14 frame
  * T-element  Phi = sum_ij C_ij theta(a_i,a_j),  C = (G^-1 U) v (G^-1 U)^T  (same-weight identification as
    in B's Mixed forms), v(mL,mR) = Bose sum of the column with L-slot mL and R-slot mR (symmetrized)
  * B_hi = B5_fourspan_extreme.higher, outputs of exterior degree < 12 (the degrees B's rows use).
Usage: python3 n9_hook_rotation.py NCOLS SEED
"""
import os
import sys, json, time, itertools
import numpy as np
sys.path.insert(0, os.environ.get('N9_BWORK','<private-archive>/n9/bwork')); sys.path.insert(0, os.environ.get('N9_ARCH','<private-archive>/n9/arch/research/work'))
import n9_fibre as F
import B5_sixplane_raw as A
import B5_fourspan_angular_jet_fixed as JF
from seven_gram_crossed_cartan import exterior_row
from seven_gram_symmetric_cartan import perm_indices
from seven_corner_terminal_rank import emap
from seven_gram_two_triples import es
from seven_fiveplane_boundary import det
P = F.P

def chiral_setup():
    V, H, hw, basis = F.module('hook')
    items = [(w, i, v) for w, vs in sorted(basis.items()) for i, v in enumerate(vs)]
    zc = [(w, i, v) for w, i, v in items if sum(w) == 0]
    masks31 = [m for m in range(4096)
               if sum((m >> (2 * h)) & 1 for h in range(6)) == 3 and sum((m >> (2 * h + 1)) & 1 for h in range(6)) == 1]
    mi = {m: k for k, m in enumerate(masks31)}
    j0 = int(np.flatnonzero(V[:, 23])[0]); f0 = int(V[j0, 23])
    U = np.zeros((len(zc), len(masks31)), dtype=np.int64)
    for r, (w, i, a) in enumerate(zc):
        # (3,1)-occupancy part of a = V[:,23] (x) u ; read u from flavour row j0
        for m in masks31:
            U[r, mi[m]] = int(a[j0, m]) * pow(f0, -1, P) % P
        # check rank-one structure
        sub = a[:, masks31] % P
        assert np.array_equal(sub, np.outer(V[:, 23], U[r]) % P), 'not rank one'
    # same-key Gram inverse per weight block
    GiU = np.zeros_like(U)
    weights = sorted({w for w, _, _ in zc})
    for w in weights:
        rows = [r for r, (ww, _, _) in enumerate(zc) if ww == w]
        G = U[rows] @ U[rows].T % P
        Gi = inv_mod(G)
        GiU[rows] = Gi @ U[rows] % P
    return V, H, zc, masks31, GiU

def inv_mod(a):
    n = len(a); A_ = np.concatenate((a % P, np.eye(n, dtype=np.int64)), axis=1)
    for j in range(n):
        i = next(i for i in range(j, n) if A_[i, j])
        A_[[i, j]] = A_[[j, i]]; A_[j] = A_[j] * pow(int(A_[j, j]), -1, P) % P
        for i in range(n):
            if i != j: A_[i] = (A_[i] - A_[i, j] * A_[j]) % P
    return A_[:, n:]

def theta_table(V, H, zc):
    tab = {}
    for x, (wa, ia, a) in enumerate(zc):
        for y, (wb, ib, b) in enumerate(zc):
            PM = F._pair_matrix(a, b, H)
            cols = {}
            for m in F.targets(a, b):
                v = F._read(m, PM)
                if v: cols[m] = v
            tab[x, y] = cols
    return tab

def label_rows(Z):
    l = Z[[0, 1, 13, 12]]
    lab = [Z[2], Z[3], Z[4], Z[9], Z[10], Z[11]]
    return l, lab

def template_values(ts_flat, Z, masks31):
    """A[t][k, sigma]: template t at (3,1)-label slot masks31[k]"""
    l, lab = label_rows(Z)
    r4 = exterior_row(l)
    r5 = {h: exterior_row(np.vstack((l, lab[h]))) for h in range(6)}
    out = [np.zeros((len(masks31), 5040), dtype=np.int64) for _ in ts_flat]
    cache7 = {}
    for k, m in enumerate(masks31):
        s0 = tuple(h for h in range(6) if (m >> (2 * h)) & 1)
        s1 = [h for h in range(6) if (m >> (2 * h + 1)) & 1][0]
        if s0 not in cache7: cache7[s0] = exterior_row(np.vstack([l] + [lab[h] for h in s0]))
        rows = {4: r4, 5: r5[s1], 7: cache7[s0]}
        for t, terms in enumerate(ts_flat):
            out[t][k] = A.values(terms, rows).astype(np.int64)
    return out, l

def run(ncols=204, seed=89801, verbose=True):
    V, H, zc, masks31, GiU = chiral_setup()
    t0 = time.time()
    tab = theta_table(V, H, zc)
    if verbose: print('theta table', len(tab), round(time.time() - t0), 's', flush=True)
    rec = json.loads(open(os.path.join(os.environ.get('N9_BWORK','<private-archive>/n9/bwork'),'B5-raw-six-211.json')).read())
    gs = rec['templates']; ts = [[A.prep(g) for g in gset] for gset in gs]
    flat = [t for tt in ts for t in tt]; off = np.cumsum([0] + [len(x) for x in ts])
    sel = [p[1] for p in rec['pivots']][:ncols]
    pats = [rec['patterns'][i] for i in sel]
    Z, _ = JF.frames(seed)
    Avals, l = template_values(flat, Z, masks31)
    ms = np.array([det(l[:, [2 * i + s for i in v for s in (0, 1)]]) % P for v in es], dtype=np.int64)
    mass = ms[emap.T]  # (5040,21)
    per = perm_indices()
    zero_charge_mask = np.array([sum(((m >> (2 * h + s)) & 1) * (1 if h < 3 else -1) for h in range(6) for s in (0, 1)) == 0
                                 for m in masks31])
    results = []
    for c, (x, j, y, k, perm, ed) in enumerate(pats):
        a = Avals[off[x] + j]; b = Avals[off[y] + k]
        q = per(perm)
        w = np.ones(5040, dtype=np.int64)
        for e in ed: w = w * mass[:, e] % P
        bq = b[:, q]
        v = ((a * w) % P @ bq.T % P + (bq * w) % P @ a.T % P) % P  # v[mL,mR]: a on L-slot, b on R-slot, + swap
        # charge selection check (split frame): nonzero only on zero-charge slots
        off_support = int(np.count_nonzero(v[~zero_charge_mask, :])) + int(np.count_nonzero(v[:, ~zero_charge_mask]))
        C = GiU @ v % P @ GiU.T % P
        Phi = {}
        for (xx, yy), cols in tab.items():
            cxy = int(C[xx, yy])
            if not cxy: continue
            for m, val in cols.items():
                F.E.add(Phi, m, cxy * val)
        out = {m: z for m, z in F.E.higher(Phi).items() if m.bit_count() < 12}
        nz_in = sum(1 for m in Phi if m.bit_count() <= 12)
        results.append(dict(col=c, pattern_index=sel[c], v_nonzero=int(np.count_nonzero(v)), off_support=off_support,
                            phi_terms=nz_in, bhi_low_nonzero=len(out),
                            bhi_by_degree={d: sum(1 for m in out if m.bit_count() == d) for d in (6, 10)}))
        if verbose and (c < 5 or c % 25 == 0):
            print(c, results[-1], flush=True)
    return results

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 204
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 89801
    res = run(n, seed)
    bad = [r for r in res if r['bhi_low_nonzero']]
    print('columns', len(res), 'with B_hi(Phi)!=0 in degrees 6/10:', len(bad), flush=True)
    json.dump(res, open(f'hook_rotation_{n}_{seed}.json', 'w'))
