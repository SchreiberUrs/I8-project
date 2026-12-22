"""C9.2 (track C): the external-derivative sub-sector E1 of the m = 5 sector of Omega o Q^18, exactly, on the normal line.

Omega o Q^18 = Omega^{[18 r-insertions]} (C0008_susyward), the r-Berezin needs 5 r's from integrand + regulator:
  (4,Theta)  the m = 4 sector with one regulator row (r theta): bounded by the C9.1(a) mechanism (see REPORT);
  (5)        the m = 5 sector.  E1 := its patterns that are the m = 4 skeleton (b0^5 + 4 loop R1 + 1 loop R0, or
             b0^4 b1a + 3 loop R1 + 2 loop R0) with ONE external R0 replaced by the external R1 (r D acting on that
             external field).  All 9 normal D's still saturate with U (factorized), the extra D acts on the field.
E1 term (pattern, external vertex j, slot assignment of the 5 slots A' in chain order):
    sign * coef * det[9 pi-columns | U],  with vertex j's external R0 coefficient C_j[b] replaced by
    x_s[b] = sum_Z e_s[b]_Z I^{(j)}_Z,   e_s[b] = - sum_a Llow[a,b] V1[s][a],   I^{(j)}_Z = int Psi..(D_{e_Z} F_j)..Lambda,
(the theta-integral is linear in the D-vector, so it is contracted into the coefficient), D_v = v.d - 1/2 v^T K(p_j) theta.
Signs: the eps-saturated rule of C0008_factor (r's moved to the far left past odd items; permutation sign of
(assignment in chain order + B), |B| = 18 now even), field j's parity flipped (D_v F_j), inversions D-row before odd field.
The parity/inversion convention for a D-acted field is checked against the Wick-Pfaffian engine (C0007_wick) on
random terms (mode 'validate').
Output: Omega_E1(t) exactly (interpolation, verified at extra points), its Laurent at t = 0, and /det B.
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, Kof, interp_check
from C0004_bghost import P, inv, bil, lowered, c_term, AX
import C0004_ckb as CK
from C0005_bcheck import XPoint, b0_vec
from C0005_sfcalc import R_tensors
from C0006_pfaff import berezin_pf

VERT_CHAIN = (4, 3, 2, 1, 0)


class E1(L.Setup):
    def __init__(self, Aprime=(0, 1, 2, 3, 4), **kw):
        super().__init__(Aset=tuple(Aprime[:4]), **kw)
        self.Ap = list(Aprime)
        self.B = [b for b in range(23) if b not in self.Ap]          # 18 regulator slots

    def base_fields(self, t, mode='Lambda'):
        lam = self.lam(t)
        out = []
        for vj in VERT_CHAIN:
            if vj == self.lamv:
                out.append(self.lambda_terms(t, mode))
            else:
                c, rows, M = self.leg32(vj, lam)
                out.append([(c, list(rows), M)])
        return out

    def integrate(self, fields):
        tot = 0
        for combo in itertools.product(*fields):
            ctot = 1
            rows_all, Mtot = [], np.zeros((32, 32), dtype=np.int64)
            for (c, rows, M) in combo:
                ctot = ctot * c % P
                rows_all += rows
                Mtot = (Mtot + M) % P
            if ctot:
                tot = (tot + ctot * berezin_pf([list(map(int, r)) for r in rows_all], Mtot.tolist(), 32)) % P
        return tot

    def dfield(self, terms, j, v):
        Kp = Kof(self.p_low[j])
        srow = mmod(np.array(v, dtype=np.int64).reshape(1, 32), ((-inv(2)) * Kp) % P).reshape(32)
        out = []
        for (c, rows, M) in terms:
            out += self.apply_lin(c, rows, M, np.array(v, dtype=np.int64) % P, srow)
        return out

    def ivec(self, t, j, mode='Lambda'):
        base = self.base_fields(t, mode)
        idx = VERT_CHAIN.index(j)
        out = np.zeros(32, dtype=np.int64)
        for Z in range(32):
            f = list(base)
            f[idx] = self.dfield(base[idx], j, unit(Z))
            out[Z] = self.integrate(f)
        return out

    def omega(self, t, mode='Lambda', collect=False, ufix=None, jxs=(0, 1, 2, 3, 4), slots=None, Bset=None,
              theta_slot=None, ivec_fn=None, cache=None):
        lam = self.lam(t)
        lb = self.lb
        slots_all = list(self.Ap if slots is None else slots)
        Bset = self.B if Bset is None else Bset
        pts = {}

        def pt_k(klow):
            key = tuple(int(x) for x in klow)
            if key not in pts:
                pts[key] = XPoint(lam, lb, [self.rbasis[a] for a in self.Ap[:4]], klow)
            return pts[key]
        pt0 = pt_k(self.k_low[0])
        ie = pt0.ie
        Mu = pt0.Mu
        Llow = lowered(bil(lam, lam, 2), (0, 1))
        V1num, _, _ = R_tensors(Mu, [bil(lb, self.rbasis[a], 2) for a in self.Ap[:4]], lam)
        V1 = {a: V1num(bil(lb, self.rbasis[a], 2)) * ie % P * ie % P for a in slots_all}       # [b, Z]
        A1 = {}
        for a in slots_all:
            ptA = XPoint(lam, lb, [self.rbasis[a]], self.k_low[0])
            Am, _ = CK.b1_ops(ptA, c_term(ptA, CK.b1_piece, 1, [0]))
            A1[a] = (-Am) % P
        b0v = [b0_vec(pt_k(kl), pt_k(kl).ie * pt_k(kl).Ml % P) for kl in self.k_low]
        Cj = []
        for j in range(5):
            R0e = ie * (Mu.astype(object).dot(self.p_low[j].astype(object)) % P) % P
            Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
        MuK = [(Mu.astype(object).dot(self.k_low[j].astype(object)) % P) for j in range(5)]
        # external R1 vectors e_s[b] and their contraction with I^{(j)}
        if ivec_fn is not None:
            Iv = {j: ivec_fn(j) for j in jxs}
        elif ufix is None:
            Iv = {j: self.ivec(t, j, mode) for j in jxs}
        else:                       # S-side only: a fixed generic functional u in place of the theta-integral
            Iv = {j: np.array(ufix, dtype=np.int64) % P for j in jxs}
        X = {}
        for j in jxs:
            for s in slots_all:
                Es = np.zeros((11, 32), dtype=object)
                for b in AX:
                    Es[b] = (-sum(int(Llow[a, b]) * V1[s][a].astype(object) for a in AX)) % P
                X[(j, s)] = np.array([int(Es[b].dot(Iv[j].astype(object)) % P) for b in AX], dtype=np.int64)

        def loopR0_of(cvec, j):
            return int(ie * int(sum(int(cvec[b]) * int(MuK[j][b]) for b in AX) % P) % P)

        def w_of(cvec, a):
            return ((-1) * sum(int(cvec[b]) * V1[a][b] for b in AX)) % P
        Ucols = [(u[0] + t * u[1]) % P for u in self.Upar]
        prop_order = [0, 4, 3, 2, 1]
        patterns = [dict(b1a=None, R0=(r0,)) for r0 in range(5)]
        patterns += [dict(b1a=ib, R0=r0s) for ib in range(5) for r0s in itertools.combinations(range(5), 2)]
        total = 0
        nterms = 0
        self.collected = []
        for jx in jxs:
            for pat in patterns:
                items = []
                for pos in range(5):
                    prop = prop_order[pos]
                    items.append(('B1a',) if pat['b1a'] == prop else ('D', b0v[prop]))
                    vj = VERT_CHAIN[pos]
                    par = 0 if vj == self.lamv else 1
                    if vj == jx:
                        items.append(('X', vj))                      # external R1: r + D on the field
                        par ^= 1
                    items.append(('F', par))
                    items.append(('R0', vj) if vj in pat['R0'] else ('R1', vj))
                rpos = [i for i, it in enumerate(items) if it[0] in ('R1', 'B1a', 'X')]
                assert len(rpos) == 5
                for sig in itertools.permutations(slots_all, 5):
                    sign = 1
                    odd = 0
                    cols, dpos = [], []
                    pair = None
                    coef = 1
                    ri = 0
                    sext = sig[[i for i in rpos].index(next(i for i, it in enumerate(items) if it[0] == 'X'))]
                    for i, it in enumerate(items):
                        k = it[0]
                        if k == 'F':
                            odd += it[1]
                        elif k == 'D':
                            cols.append(it[1]); dpos.append(i); odd += 1
                        elif k == 'X':
                            a = sig[ri]; ri += 1
                            if odd % 2:
                                sign = -sign
                        elif k == 'R0':
                            vj = it[1]
                            cv = X[(vj, sext)] if vj == jx else Cj[vj]
                            coef = coef * loopR0_of(cv, vj) % P
                        elif k == 'R1':
                            vj = it[1]
                            a = sig[ri]; ri += 1
                            if odd % 2:
                                sign = -sign
                            cv = X[(vj, sext)] if vj == jx else Cj[vj]
                            cols.append(w_of(cv, a)); dpos.append(i); odd += 1
                        else:   # B1a
                            a = sig[ri]; ri += 1
                            if odd % 2:
                                sign = -sign
                            pair = (len(cols), a, i)
                            dpos += [i, i]
                    # |B| = 18 even: no par_chain sign
                    perm = list(sig) + list(Bset) + ([] if theta_slot is None else [theta_slot])
                    if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                        sign = -sign
                    fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
                    invs = sum(sum(1 for f in fpos if f > dp) for dp in dpos)
                    if invs % 2:
                        sign = -sign
                    if coef == 0:
                        continue
                    det = self.det_with_pair(cols, Ucols, pair, A1)
                    val = sign * coef % P * det % P
                    total = (total + val) % P
                    nterms += 1
                    if collect:
                        self.collected.append(dict(items=items, sig=sig, sign=sign, inv=invs % 2, coef=coef, det=det,
                                                   jx=jx, sext=sext, cols=cols, pair=pair, val=val))
        return total, nterms

    @staticmethod
    def det_with_pair(cols, Ucols, pair, A1):
        if pair is None:
            M = np.stack(cols + Ucols, axis=1)
            return int(nmod_mat([[int(x) for x in row] for row in M], P).det())
        idx, a, _ = pair
        Cm = np.stack(cols + Ucols, axis=1)
        Nt = nmod_mat([[int(x) for x in Cm[:, j]] for j in range(Cm.shape[1])], P)
        Rr, rk = Nt.rref()
        pv = [next(j for j in range(32) if int(Rr[i, j])) for i in range(rk)]
        free = [j for j in range(32) if j not in pv]
        if len(free) != 2:
            return 0
        ns = []
        for f in free:
            v = np.zeros(32, dtype=np.int64); v[f] = 1
            for i2_, pj in enumerate(pv):
                v[pj] = (-int(Rr[i2_, f])) % P
            ns.append(v)
        n1, n2 = ns
        z1, z2 = unit(free[0]), unit(free[1])
        Mz = np.concatenate([Cm, z1.reshape(32, 1), z2.reshape(32, 1)], axis=1)
        dz = int(nmod_mat([[int(x) for x in row] for row in Mz], P).det())
        den = (int(n1 @ z1) * int(n2 @ z2) - int(n1 @ z2) * int(n2 @ z1)) % P
        kap = dz * inv(den) % P
        Aa = A1[a]
        val = (int(n1.astype(object) @ Aa.astype(object) @ n2.astype(object)) -
               int(n2.astype(object) @ Aa.astype(object) @ n1.astype(object))) % P
        return kap * val % P


def validate(st, t=5, nchk=8):
    """D-acted field: STr(c-number chain) = (-1)^inv det[pi|U] * I^{(j,v)} against the Wick-Pfaffian engine."""
    import C0007_wick as W
    from C0008_validate_loc import Dop_item
    rng = np.random.default_rng(77)
    lam = st.lam(t)
    res = []
    b0 = [rng.integers(0, P, 32) for _ in range(9)]
    Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
    for trial in range(nchk):
        jx = int(rng.integers(0, 5))
        v = rng.integers(0, P, 32)
        # random skeleton: 9 D-rows interleaved with the 5 fields in chain order (positions random)
        nD_before = sorted(rng.integers(0, 6, 9).tolist())       # number of fields before each D-row
        base = st.base_fields(t) if hasattr(st, 'base_fields') else None
        fields_terms = base
        idx = VERT_CHAIN.index(jx)
        fields_terms = list(base)
        fields_terms[idx] = st.dfield(base[idx], jx, v)
        # factorized
        items = []
        pos = 0
        for fi in range(5):
            while pos < 9 and nD_before[pos] == fi:
                items.append(('D', pos)); pos += 1
            vj = VERT_CHAIN[fi]
            par = (0 if vj == st.lamv else 1) ^ (1 if vj == jx else 0)
            items.append(('F', par, fi))
        while pos < 9:
            items.append(('D', pos)); pos += 1
        fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
        dpos = [i for i, it in enumerate(items) if it[0] == 'D']
        invs = sum(sum(1 for f in fpos if f > d) for d in dpos) % 2
        det = int(nmod_mat([[int(x) for x in row] for row in np.stack(b0 + Ucols, axis=1)], P).det())
        I = st.integrate(fields_terms)
        fac = (-1 if invs else 1) * det % P * I % P
        # engine: chain of D-rows (theta-part with a fixed K) and Gaussian fields (sum over the field's terms)
        Kc = L.Kof(st.k_low[0])
        eng = 0
        for combo in itertools.product(*fields_terms):
            chain = []
            ctot = 1
            for it in items:
                if it[0] == 'D':
                    chain.append(Dop_item(b0[it[1]], Kc))
                else:
                    c, rows, M = combo[it[2]]
                    ctot = ctot * c % P
                    chain += [('G', M.tolist())] + [('L', [int(x) for x in r], [0] * 32) for r in rows]
            if ctot:
                tail = [Dop_item(u, Kc) for u in Ucols]
                eng = (eng + ctot * W.stra(32, chain + tail)) % P
        res.append(dict(jx=jx, factorized=fac, engine=eng, agree=(fac == eng)))
        print(res[-1], flush=True)
    return res


if __name__ == '__main__':
    t0 = time.time()
    mode = sys.argv[2] if len(sys.argv) > 2 else 'run'
    st = E1(lamv=int(_os.environ.get('LAMV', '0')))
    if mode == 'validate':
        r = validate(st)
        print('agree', sum(x['agree'] for x in r), 'of', len(r), 'nonzero', sum(1 for x in r if x['engine']))
        json.dump(dict(prime=P, checks=r), open('C0009-e1-validate%s.json' % L.H.SUF, 'w'), indent=1)
        sys.exit(0)
    if mode == 'time':
        tt = time.time(); v, n = st.omega(5); print('omega_E1(5)', v, 'terms', n, 'seconds', round(time.time() - tt, 1))
        sys.exit(0)
    NS = int(_os.environ.get('NS_PTS', '60'))
    SH = int(_os.environ.get('SH', '30'))
    ts = list(range(2, 2 + NS + 4))
    vals = {}
    for i, t in enumerate(ts):
        vals[t], n = st.omega(t)
        if i % 5 == 0:
            print('t', t, 'Omega_E1', vals[t], 'terms', n, round(time.time() - t0, 1), flush=True)
    coef, ok = interp_check(vals, ts[:NS], ts[NS:], SH)
    low = next((e for e, c in enumerate(coef) if c), None)
    lau = {e - SH: c for e, c in enumerate(coef) if c}
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    Bv = {}
    for t in ts[:24]:
        Uc = [(u[0] + t * u[1]) % P for u in st.Upar]
        Bv[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())
    Bc, Bok = interp_check(Bv, ts[:20], ts[20:24], 0)
    vB = next(e for e, c in enumerate(Bc) if c)
    out_ = {}
    if lau:
        rem = dict(lau); nmin = min(lau); idd = inv(Bc[vB]); dB = {e: c for e, c in enumerate(Bc) if c}
        for k in range(30):
            e = nmin + k
            q = rem.get(e, 0) % P * idd % P
            if q:
                out_[e - vB] = q
                for de, dc in dB.items():
                    rem[e + de - vB] = (rem.get(e + de - vB, 0) - q * dc) % P
    print('Omega_E1 * t^%d polynomial verified' % SH, ok, 'degree', len(coef) - 1, 'lowest power', None if low is None else low - SH)
    print('Omega_E1 / det B: leading', min(out_) if out_ else None, ' t^-k (k>=5):', {e: v for e, v in sorted(out_.items()) if e <= -5})
    json.dump(dict(prime=P, Aprime=st.Ap, lamv=st.lamv, verified=ok, shift=SH, coeffs=coef,
                   laurent={str(k): v for k, v in sorted(lau.items())}, detB_order=vB, detB_verified=Bok,
                   withB={str(k): v for k, v in sorted(out_.items())}, seconds=round(time.time() - t0, 1)),
              open('C0009-e1%s.json' % L.H.SUF, 'w'), indent=1)
