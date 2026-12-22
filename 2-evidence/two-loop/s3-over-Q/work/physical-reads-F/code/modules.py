"""FOLLOWUP-004 item 2: module facts over R = Q[h1..h5] by exact (mod p = 2^31-1) linear algebra degree by degree.
M_mu = coker(R(-1) --h--> R^5), M_gamma = ker(R^5 --h.--> R(+1)), M_b = coker(R^5 --h.--> R(+1)) = R/(h);
Koszul complex K(h;R) exactness (=> linear resolutions), Koszul homology of M_gamma (= Tor(k, M_gamma)), and fibre ranks."""
from itertools import combinations, combinations_with_replacement
import random
from math import comb
P = 2147483647
def monos(d): return list(combinations_with_replacement(range(5), d)) if d >= 0 else []
def mkey(m): return tuple(sorted(m))
def rank(rows, ncols):
    rows = [dict(r) for r in rows if r]; piv = {}; rk = 0
    for r in rows:
        r = {k: v % P for k, v in r.items() if v % P}
        while r:
            c = min(r)
            if c in piv:
                pr = piv[c]; f = r[c] * pow(pr[c], P - 2, P) % P
                for k, v in pr.items():
                    y = (r.get(k, 0) - f * v) % P
                    if y: r[k] = y
                    else: r.pop(k, None)
            else: piv[c] = r; rk += 1; break
    return rk
# Koszul complex K_k = wedge^k R^5 (generators e_S, |S|=k, internal degree shift k), d(e_S) = sum_i (+-) h_i e_{S-i}
def koszul_matrix(k, d):
    """map K_k in total degree d -> K_{k-1} in total degree d; columns = basis of source as rows (row vectors)."""
    src = [(S, m) for S in combinations(range(5), k) for m in monos(d - k)]
    tgt = {(T, mkey(m)): n for n, (T, m) in enumerate((T, m) for T in combinations(range(5), k - 1) for m in monos(d - k + 1))}
    rows = []
    for S, m in src:
        r = {}
        for pos, i in enumerate(S):
            T = tuple(x for x in S if x != i); mm = mkey(m + (i,))
            r[tgt[(T, mm)]] = r.get(tgt[(T, mm)], 0) + (-1) ** pos
        rows.append(r)
    return rows, len(src), len(tgt)
print('Koszul complex K(h;R): homology dims by (k, total degree d), expect only H_0 = k in degree 0')
bad = []
for d in range(0, 8):
    ranks = {}
    for k in range(0, 7):
        if k == 0 or k > 5 or d - k + 1 < 0: ranks[k] = 0; continue
        rows, ns, nt = koszul_matrix(k, d); ranks[k] = rank(rows, nt)
    for k in range(0, 6):
        dimK = comb(5, k) * (comb(d - k + 4, 4) if d - k >= 0 else 0)
        H = dimK - ranks.get(k, 0) - ranks.get(k + 1, 0)
        if H and not (k == 0 and d == 0): bad.append((k, d, H))
print('  nonzero homology outside (0,0) for d <= 7:', bad if bad else 'none')
# Hilbert functions
print('Hilbert functions d=0..6:')
for d in range(0, 7):
    R5 = 5 * comb(d + 4, 4); Rd1 = comb(d + 5, 4); Rdm1 = comb(d + 3, 4) if d >= 1 else 0
    # M_mu: coker of R_{d-1} -> R^5_d (injective) ; M_gamma: ker R^5_d -> R_{d+1} ; M_b: coker R^5_{d-1} -> R_d
    rows, ns, nt = koszul_matrix(1, d + 1)       # K_1 in degree d+1 = R^5_d -> R_{d+1}
    rk = rank(rows, nt)
    mg = R5 - rk
    rows_b, _, ntb = koszul_matrix(1, d); mb = comb(d + 4, 4) - rank(rows_b, ntb)
    print('  d=%d  M_mu %d (pred 5C(d+4,4)-C(d+3,4) = %d)  M_gamma %d (pred 5C(d+4,4)-C(d+5,4) = %d)  M_b %d (pred %d)'
          % (d, R5 - Rdm1, 5 * comb(d + 4, 4) - Rdm1, mg, 5 * comb(d + 4, 4) - comb(d + 5, 4) if d >= 0 else 0, mb, 1 if d == 0 else 0))
# Tor_r(k, M_gamma) = H_r(K(h; M_gamma)); M_gamma = image(K_2 -> K_1) = ker(K_1 -> K_0) (exactness above), so
# H_r(h; M_gamma) = H_{r+1}... via the short exact sequences of the exact Koszul complex: concentrated in internal degree r+1.
