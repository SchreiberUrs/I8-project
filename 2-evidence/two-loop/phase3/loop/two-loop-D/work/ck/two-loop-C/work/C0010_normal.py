"""C10.3 (track C): the normal measurement v -> (lambda g^a v)_a on the line lambda(t) = e0 + t e7.
(i) rank of v -> (e0 g^a v) at the Cartan point and generic rank on the line;
(ii) d = order of the degeneracy: ord_t det_9[(sum_a c_ka lambda g^a) g_i] for generic constant g_i, c (normalized
     against det[g | U]/det B, which is t-regular for generic g);
(iii) orders of the normal measurements of the blocks: lambda g^a b0, lambda g^a w(j,a'), and their raw orders.
Bilinear (x g^a y) as in C0004_bghost.bil (k = 1)."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import interp_check, mmod
from C0009_blocks import Blocks
from C0004_bghost import P, bil, AX

st = L.Setup()
E = np.eye(32, dtype=np.int64)
# matrices N_a with (x g^a y) = x^T N_a y
Na = np.zeros((11, 32, 32), dtype=np.int64)
for i in range(32):
    for j in range(32):
        Na[:, i, j] = bil(E[i], E[j], 1) % P
def meas(lam):
    return np.array([(lam.astype(object).dot(Na[a].astype(object))) % P for a in AX], dtype=np.int64)   # 11 x 32
r0 = nmod_mat(meas(st.lam(0)).tolist(), P).rank()
r5 = nmod_mat(meas(st.lam(5)).tolist(), P).rank()
rng = np.random.default_rng(8)
cmat = rng.integers(0, P, (9, 11)); gs = [rng.integers(0, P, 32) for _ in range(9)]
ts = list(range(2, 2 + 30))
vals = {}
for t in ts:
    Mt = mmod(cmat, meas(st.lam(t)))                       # 9 x 32
    vals[t] = int(nmod_mat(mmod(Mt, np.stack(gs, axis=1)).tolist(), P).det())
co, ok = interp_check(vals, ts[:26], ts[26:], 0)
d = next(e for e, x in enumerate(co) if x)
# block measurements
B = Blocks(st)
bv = {}
for t in ts[:24]:
    o = B.at(t)
    M = meas(st.lam(t))
    bv[t] = dict(b0=[mmod(M, o['b0_%d' % j].reshape(32, 1)).reshape(11) for j in range(5)],
                 w=[mmod(M, o['w_%d_%d' % (j, a)].reshape(32, 1)).reshape(11) for j in range(5) for a in st.A])
def order(f, SH=8):
    v = {t: f(t) for t in ts[:24]}
    x = {t: np.array(v[t], dtype=object) for t in v}
    best = None
    for comp in range(len(x[ts[0]])):
        cc, okc = interp_check({t: int(x[t][comp]) for t in ts[:24]}, ts[:20], ts[20:24], SH)
        nz = next((e for e, y in enumerate(cc) if y), None)
        if nz is not None:
            best = nz - SH if best is None else min(best, nz - SH)
    return best
ob0 = [order(lambda t, j=j: bv[t]['b0'][j]) for j in range(5)]
ow = [order(lambda t, k=k: bv[t]['w'][k]) for k in range(20)]
res = dict(prime=P, rank_meas_cartan=r0, rank_meas_t5=r5, degeneracy_order_d=d, fit_ok=ok,
           meas_order_b0=ob0, meas_order_w=sorted(set(ow)))
print(res)
json.dump(res, open('C0010-normal%s.json' % L.H.SUF, 'w'), indent=1)
