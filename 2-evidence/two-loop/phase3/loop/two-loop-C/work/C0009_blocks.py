"""C9.1(a) (track C): t-orders of the building blocks of the localized channel on A's normal line (generic lbar).

For each block we report the explicit eta-power in its definition and its actual t-order at t = 0, both as a vector and
'mod T': the order of its component normal to the 23-plane T(t) = span U(t), measured as
    ord det[c | U(t) | Z_8] - ord det[g | U(t) | Z_8]       (Z_8, g fixed generic vectors),
which is the order that enters the normalized determinant det[cols | U]/det B.
Blocks: eta, L = lambda g_ab lambda, b0 D-vectors (5 propagators), R1 columns w(j,a) (vertex-contracted), V1[a] rows,
loop R0, the b1a 2-form (normal-normal block), and the 9-column normalized determinants of a few patterns.
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0004_bghost import P, bil, lowered, c_term, AX
import C0004_ckb as CK
from C0005_bcheck import XPoint, b0_vec
from C0005_sfcalc import R_tensors

NPT = 40
SH = 12


def det(cols):
    M = np.stack(cols, axis=1)
    return int(nmod_mat([[int(x) for x in row] for row in M], P).det())


def order(vals, ts):
    """vals: dict t -> array/int (Laurent in t); order at 0 via t^SH * f fitted on NPT points, verified on 4."""
    xs = ts[:NPT]
    Vm = nmod_mat([[pow(x, e, P) for e in range(NPT)] for x in xs], P).inv()
    Vi = np.array([[int(Vm[i, k]) for k in range(NPT)] for i in range(NPT)], dtype=object)
    Y = np.stack([np.atleast_1d(np.array(vals[x], dtype=object)).reshape(-1) * pow(x, SH, P) % P for x in ts], axis=1)
    Cf = Y[:, :NPT].dot(Vi.T) % P
    ok = True
    for jj, x in enumerate(ts[NPT:]):
        pw = np.array([pow(x, e, P) for e in range(NPT)], dtype=object)
        if np.any((Cf.dot(pw) - Y[:, NPT + jj]) % P):
            ok = False
    nzc = [e for e in range(NPT) if np.any(Cf[:, e] % P)]
    return (None if not nzc else nzc[0] - SH), ok


class Blocks:
    def __init__(self, st):
        self.st = st
        rng = np.random.default_rng(99)
        self.Z = [rng.integers(0, P, 32) for _ in range(8)]
        self.g = rng.integers(0, P, 32)

    def at(self, t):
        st = self.st
        lam = st.lam(t); lb = st.lb
        slots = [st.rbasis[a] for a in st.A]
        pts = {}

        def pt_k(klow):
            key = tuple(int(x) for x in klow)
            if key not in pts:
                pts[key] = XPoint(lam, lb, slots, klow)
            return pts[key]
        pt0 = pt_k(st.k_low[0]); ie = pt0.ie; Mu = pt0.Mu
        Llow = lowered(bil(lam, lam, 2), (0, 1))
        V1num, _, _ = R_tensors(Mu, [bil(lb, s, 2) for s in slots], lam)
        V1 = {a: V1num(bil(lb, st.rbasis[a], 2)) * ie % P * ie % P for a in st.A}
        A1 = {}
        for si, a in enumerate(st.A):
            Am, _ = CK.b1_ops(pt0, c_term(pt0, CK.b1_piece, 1, [si]))
            A1[a] = (-Am) % P
        b0v = [b0_vec(pt_k(kl), pt_k(kl).ie * pt_k(kl).Ml % P) for kl in st.k_low]
        Cj = []
        for j in range(5):
            R0e = ie * (Mu.astype(object).dot(st.p_low[j].astype(object)) % P) % P
            Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
        loopR0 = [int(ie * int(sum(int(Cj[j][b]) * int((Mu.astype(object).dot(st.k_low[j].astype(object)) % P)[b])
                                   for b in AX) % P) % P) for j in range(5)]
        w = {(j, a): ((-1) * sum(int(Cj[j][b]) * V1[a][b] for b in AX)) % P for j in range(5) for a in st.A}
        U = [(u[0] + t * u[1]) % P for u in st.Upar]
        out = dict(eta=st.eta(t), ie=ie, L=Llow.reshape(-1), Lie=(Llow * ie % P).reshape(-1),
                   Mu=np.array(Mu).reshape(-1) % P)
        dg = det([self.g] + U + self.Z)
        out['dg'] = dg
        for j in range(5):
            out['b0_%d' % j] = b0v[j]
            out['b0n_%d' % j] = det([b0v[j]] + U + self.Z)
            out['C_%d' % j] = Cj[j]
            out['R0loop_%d' % j] = loopR0[j]
        for a in st.A:
            out['V1_%d' % a] = np.array(V1[a]).reshape(-1)
            out['A1_%d' % a] = np.array(A1[a]).reshape(-1)
            out['A1nn_%d' % a] = int((self.Z[0].astype(object) @ A1[a].astype(object) @ self.Z[1].astype(object)) % P)
            for j in range(5):
                out['w_%d_%d' % (j, a)] = w[(j, a)]
                out['wn_%d_%d' % (j, a)] = det([w[(j, a)]] + U + self.Z)
        # normalized 9-column dets: pattern (i) with R0 at vertex 0, sigma = identity
        cols = []
        A = st.A
        ri = 0
        for pos, (prop, vj) in enumerate(zip([0, 4, 3, 2, 1], [4, 3, 2, 1, 0])):
            cols.append(b0v[prop])
            if vj != 0:
                cols.append(w[(vj, A[ri])]); ri += 1
        out['det9_i'] = det(cols + U)
        out['det9_b0only'] = det(b0v + U + self.Z[:4])
        out['det9_wonly'] = det([w[(vj, A[k])] for k, vj in enumerate([4, 3, 2, 1])] + U + self.Z[:5])
        out['U0rank'] = int(nmod_mat([[int(x) for x in row] for row in np.stack([u[0] for u in st.Upar], axis=1)], P).rank())
        return out


def main():
    t0 = time.time()
    st = L.Setup()
    B = Blocks(st)
    ts = list(range(2, 2 + NPT + 4))
    vals = {}
    for t in ts:
        vals[t] = B.at(t)
    keys = [k for k in vals[ts[0]] if k != 'U0rank']
    res = {}
    for k in keys:
        o, ok = order({t: vals[t][k] for t in ts}, ts)
        res[k] = (o, ok)
    og = res['dg'][0]
    summary = dict(prime=P, U0_rank=vals[ts[0]]['U0rank'], ord_dg=og)
    for k, (o, ok) in res.items():
        summary[k] = dict(order=o, verified=ok)
        if k.startswith(('b0n_', 'wn_')) and o is not None:
            summary[k]['normal_order'] = o - og
    for k in ['det9_i', 'det9_b0only', 'det9_wonly']:
        if res[k][0] is not None:
            summary[k]['normalized_order'] = res[k][0] - og
    for k, v in summary.items():
        print(k, v, flush=True)
    summary['seconds'] = round(time.time() - t0, 1)
    json.dump(summary, open('C0009-blocks%s.json' % L.H.SUF, 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
