import time, numpy as np
import timing_moment_method as M
T1 = M.T1; P = M.P
def run():
    t = {}
    t0 = time.time()
    C2 = M.chain_poly(M.path2, M.types2); C3 = M.chain_poly(M.path3, M.types3)
    t['chains'] = time.time() - t0; t0 = time.time()
    tot2 = sum(M.mom[l] for l in M.path2) % P; tot3 = sum(M.mom[l] for l in M.path3) % P
    U1 = np.stack([(int(tot2[j]) * C2 + M.shift(C2, j, M.S4)) % P for j in range(5)])
    W0 = np.stack([(int(tot3[l]) * C3 + M.shift(C3, l, M.S4)) % P for l in range(5)])
    W1 = np.stack([M.shift(W0, i, M.S4) for i in range(5)])
    N = np.zeros((126, 126), dtype=np.int64)
    for idx in np.argwhere(M.eps):
        i, j, k, l, m = idx; sg = int(M.eps[i, j, k, l, m])
        N = (N + sg * ((U1[j, :, k, :].T @ W1[i, l, :, m, :]) % P)) % P
        Bt = np.zeros((126, 126), dtype=np.int64)
        for J in range(5):
            Bt = (Bt + np.outer(U1[j, J, k, :], W1[J, l, i, m, :])) % P
        N = (N - sg * Bt) % P
    t['numerator coefficient table (depends on polarizations)'] = time.time() - t0; t0 = time.time()
    phi2 = M.mgf_coeffs(M.path2); phi3 = M.mgf_coeffs(M.path3)
    t['moment generating functions'] = time.time() - t0; t0 = time.time()
    Tm = (((phi2[M.IDX2] * phi3[M.IDX3]) % P) * M.BN) % P
    Tm = (Tm * M.FW) % P
    t['pair table K (momenta only)'] = time.time() - t0; t0 = time.time()
    Nw = N[M.sum4[:, None], M.sum4[None, :]]
    Tagg = (M.OH.T @ ((Tm * Nw) % P) @ M.OH) % P
    val = int(np.sum((Tagg * M.XM) % P) % P)
    t['final pairing'] = time.time() - t0
    return t
acc = None
for _ in range(5):
    t = run()
    acc = t if acc is None else {k: acc[k] + t[k] for k in t}
for k, v in acc.items(): print("%-58s %.1f ms" % (k, 1000 * v / 5))
print("total %.1f ms" % (1000 * sum(acc.values()) / 5))
