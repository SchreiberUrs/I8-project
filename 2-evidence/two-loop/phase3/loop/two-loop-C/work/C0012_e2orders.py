"""C10.1(c) (track C): (6,0) sector of Omega o Q^17, sub-sector E2 = m = 4 skeleton with TWO external R1's (r D on two
external fields), n_Theta = 0: t-orders of its S-side.

The theta-factor (bilinear in the two external D-vectors) is replaced by a fixed generic rank-one functional
u1 (x) u2 (t-independent), as in C0009_e1orders.  Each term: sign * coef * det[9 pi-columns | U]; r-signs: assignment of
the 6 slots A6 in chain order, then B (17).  The leg factor is O(t^4) in every sector (C9.1(a)), so an S-side of order
t^-2 (normalized -9) allows t^-5 and t^-3 (normalized -10) would allow t^-6.
Reported: termwise order histogram (sampled terms) and the order of the full sum, for one vertex pair.
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import unit
from C0010_surplus import Surplus, PROP
from C0009_e1 import E1, VERT_CHAIN
from C0009_e1theta import A6
from C0004_bghost import P, inv, bil, lowered, AX

JP = tuple(int(x) for x in _os.environ.get('JPAIR', '1,3').split(','))
NPT = int(_os.environ.get('NPT', '40'))
SH = int(_os.environ.get('SH', '30'))
SAMPLE = int(_os.environ.get('SAMPLE', '6'))      # sigma's per pattern kept for the termwise histogram


class E2(Surplus):
    def s_side(self, t, jset, u, collect=False):
        Bset = [b for b in range(23) if b not in A6]
        slots = list(A6)
        # operator data with V1 for all 6 slots
        od = self.opdata(t, slots)
        lam = self.lam(t)
        from C0005_bcheck import XPoint
        from C0005_sfcalc import R_tensors
        pt0 = XPoint(lam, self.lb, [self.rbasis[a] for a in slots[:4]], self.k_low[0])
        ie, Mu = pt0.ie, pt0.Mu
        Llow = lowered(bil(lam, lam, 2), (0, 1))
        V1num, _, _ = R_tensors(Mu, [bil(self.lb, self.rbasis[a], 2) for a in slots[:4]], lam)
        V1 = {a: V1num(bil(self.lb, self.rbasis[a], 2)) * ie % P * ie % P for a in slots}
        Cj = []
        for j in range(5):
            R0e = ie * (Mu.astype(object).dot(self.p_low[j].astype(object)) % P) % P
            Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
        MuK = [(Mu.astype(object).dot(self.k_low[j].astype(object)) % P) for j in range(5)]
        X = {}
        for j in jset:
            for s in slots:
                Es = [(-sum(int(Llow[a, b]) * V1[s][a].astype(object) for a in AX)) % P for b in AX]
                X[(j, s)] = np.array([int(Es[b].dot(np.array(u[j], dtype=object)) % P) for b in AX], dtype=np.int64)
        loopR0_of = lambda cv, j: int(ie * int(sum(int(cv[b]) * int(MuK[j][b]) for b in AX) % P) % P)
        w_of = lambda cv, a: ((-1) * sum(int(cv[b]) * V1[a][b] for b in AX)) % P
        Ucols = [(u_[0] + t * u_[1]) % P for u_ in self.Upar]
        patterns = [dict(b1a=None, R0=(r0,)) for r0 in range(5)]
        patterns += [dict(b1a=ib, R0=r0s) for ib in range(5) for r0s in itertools.combinations(range(5), 2)]
        total, vals = 0, []
        rng = np.random.default_rng(55)
        for pi_, pat in enumerate(patterns):
            items = []
            for pos in range(5):
                prop = PROP[pos]
                items.append(('B1a', prop) if pat['b1a'] == prop else ('D', od['b0v'][prop]))
                vj = VERT_CHAIN[pos]
                par = 0 if vj == self.lamv else 1
                if vj in jset:
                    items.append(('X', vj)); par ^= 1
                items.append(('F', par))
                items.append(('R0', vj) if vj in pat['R0'] else ('R1', vj))
            perms = list(itertools.permutations(slots, len(slots)))
            keep = set(rng.choice(len(perms), SAMPLE, replace=False).tolist()) if collect else set()
            for si, sig in enumerate(perms):
                sign, odd, ri, coef = 1, 0, 0, 1
                cols, dpos, pair = [], [], None
                xs = {}
                for it in items:
                    if it[0] in ('X', 'R1', 'B1a'):
                        if it[0] == 'X':
                            xs[it[1]] = sig[ri]
                        ri += 1
                ri = 0
                odd = 0
                sign = 1
                for i, it in enumerate(items):
                    k = it[0]
                    if k == 'F':
                        odd += it[1]
                    elif k == 'D':
                        cols.append(it[1]); dpos.append(i); odd += 1
                    elif k == 'X':
                        ri += 1
                        if odd % 2:
                            sign = -sign
                        odd += 0
                    elif k == 'R0':
                        vj = it[1]
                        cv = X[(vj, xs[vj])] if vj in jset else Cj[vj]
                        coef = coef * loopR0_of(cv, vj) % P
                    elif k == 'R1':
                        vj = it[1]
                        a = sig[ri]; ri += 1
                        if odd % 2:
                            sign = -sign
                        cv = X[(vj, xs[vj])] if vj in jset else Cj[vj]
                        cols.append(w_of(cv, a)); dpos.append(i); odd += 1
                    else:
                        a = sig[ri]; ri += 1
                        if odd % 2:
                            sign = -sign
                        pair = (len(cols), a, i)
                        dpos += [i, i]
                perm = list(sig) + Bset
                if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                    sign = -sign
                fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
                if sum(sum(1 for f in fpos if f > d) for d in dpos) % 2:
                    sign = -sign
                det = E1.det_with_pair(cols, Ucols, pair, od['A1']) if coef else 0
                val = sign * coef % P * det % P
                total = (total + val) % P
                if si in keep:
                    vals.append(val)
        return total, vals


if __name__ == '__main__':
    t0 = time.time()
    st = E2(Aprime=A6[:5])
    rng = np.random.default_rng(4321)
    u = {j: rng.integers(0, P, 32) for j in range(5)}
    ts = list(range(2, 2 + NPT + 4))
    tot, samp = [], []
    for i, t in enumerate(ts):
        a, v = st.s_side(t, JP, u, collect=True)
        tot.append(a); samp.append(v)
        if i % 5 == 0:
            print('t', t, 'S_E2', a, round(time.time() - t0, 1), flush=True)
    sc = np.array([pow(t, SH, P) for t in ts], dtype=object)
    Y = np.array(samp, dtype=object).T * sc % P
    Yt = np.array(tot, dtype=object) * sc % P
    Vm = nmod_mat([[pow(x, e, P) for e in range(NPT)] for x in ts[:NPT]], P).inv()
    Vi = np.array([[int(Vm[i, k]) for k in range(NPT)] for i in range(NPT)], dtype=object)
    def fit(row):
        co = Vi.dot(row[:NPT]) % P
        ok = all(int(sum(co[e] * pow(x, e, P) for e in range(NPT)) % P) == int(row[NPT + j]) for j, x in enumerate(ts[NPT:]))
        nz = [e for e in range(NPT) if co[e]]
        return (None if not nz else nz[0] - SH), ok
    to, tok = fit(Yt)
    tords = [fit(Y[k]) for k in range(Y.shape[0])]
    res = dict(prime=P, jpair=list(JP), A6=list(A6), npts=NPT, shift=SH, total_order=to, total_fit_verified=tok,
               sampled_terms=len(tords), sampled_fits_verified=all(o[1] for o in tords),
               sampled_term_order_hist=dict(Counter(str(o[0]) for o in tords)), seconds=round(time.time() - t0, 1))
    for k, v in res.items():
        print(k, v, flush=True)
    json.dump(res, open('C0010-e2orders-j%d%d%s.json' % (JP[0], JP[1], L.H.SUF), 'w'), indent=1)
