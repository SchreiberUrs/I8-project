"""C13.2 (track C): the PHYSICAL (7,1) structure on the pinned contour, as an order count (lower bound).

Parity (REPORT-C-0012): on the pinned contour 23 r's = k eps-rows + pin + m operator slots + q_theta regulator rows;
only k even survives.  The physical m = 7 channel is (m, q_theta, k) = (7,1,14): 14 eps, the pin, 7 operator slots and
the regulator row Theta_c = (r theta)|_{r = slot c} as an EIGHTH slot, summed over its position c (as C0009_e1.omega
with theta_slot: r-permutation (assignment, B, c)).

E3Theta = the m = 4 skeleton with external R1 on vertices jset = (1,2,3), plus Theta.  The theta-integral
I(c)_{Z1 Z2 Z3} (trilinear in the external D-vectors, linear in the Theta row) is replaced by the shared generic rank-one
stand-in (w . theta_row(c)) u1 (x) u2 (x) u3.  The physical theta-integral is a linear combination of such stand-ins with
the same structure for all patterns, so the measured s-order is a LOWER BOUND for the physical family.

Validation (mode 'validate'): the same chain code with jset = (jx,), six slots, and the ACTUAL theta-vector
I^{(jx)}(c) = ivec_fast(t, jx, [theta_row(c)]) reproduces C0009_e1theta.omega_theta (physical E1Theta) value by value.
Value G(t0, s) = sum * F(s) / det B (no volume factor t^4), rational in s; flat order at s = 0; coordinate = flat + 6.
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ.setdefault('PIN', '1')
MODE = sys.argv[2] if len(sys.argv) > 2 else 'run'
_os.environ.setdefault('A6', '0,1,2,3,4,5' if MODE == 'validate' else '0,1,2,3,4,5,6,7')
import numpy as np
from C0004_bghost import P, inv, bil, lowered, AX
from C0009_e1 import E1, VERT_CHAIN
from C0010_surplus import Surplus, PROP
from C0012_sorders import contourize, detB
from C0012_denoms import ratfit_full

PATTERNS = [dict(b1a=None, R0=(r0,)) for r0 in range(5)]
PATTERNS += [dict(b1a=ib, R0=r0s) for ib in range(5) for r0s in itertools.combinations(range(5), 2)]
if _os.environ.get('PATSUB'):                       # a subset of patterns (for the s-denominator probe only)
    PATTERNS = [PATTERNS[int(i)] for i in _os.environ['PATSUB'].split(',')]


def chain_data(st, t, slots_all):
    """operator data for all slots (as Surplus.opdata / E2.s_side; XPoint from Ap[:4] as C0009_e1.omega)."""
    from C0005_bcheck import XPoint
    from C0005_sfcalc import R_tensors
    od = st.opdata(t, list(st.Ap[:4]) + [a for a in slots_all if a not in st.Ap[:4]])
    lam = st.lam(t)
    pt0 = XPoint(lam, st.lb, [st.rbasis[a] for a in st.Ap[:4]], st.k_low[0])
    ie, Mu = pt0.ie, pt0.Mu
    Llow = lowered(bil(lam, lam, 2), (0, 1))
    V1num, _, _ = R_tensors(Mu, [bil(st.lb, st.rbasis[a], 2) for a in st.Ap[:4]], lam)
    V1 = {a: V1num(bil(st.lb, st.rbasis[a], 2)) * ie % P * ie % P for a in slots_all}
    Cj = []
    for j in range(5):
        R0e = ie * (Mu.astype(object).dot(st.p_low[j].astype(object)) % P) % P
        Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
    MuK = [(Mu.astype(object).dot(st.k_low[j].astype(object)) % P) for j in range(5)]
    Es = {s: [(-sum(int(Llow[a, b]) * V1[s][a].astype(object) for a in AX)) % P for b in AX] for s in slots_all}
    Ucols = [(u_[0] + t * u_[1]) % P for u_ in st.Upar]
    return dict(od=od, ie=ie, V1=V1, Cj=Cj, MuK=MuK, Es=Es, Ucols=Ucols)


def chain_sum(st, cd, jset, Iv, slots, Bset, theta_slot=None):
    """sum over the 55 skeleton patterns and all assignments of `slots` (as C0012_e2orders.E2.s_side), external
    theta-vectors Iv[j]; r-sign from the permutation (assignment, Bset, theta_slot)."""
    ie, V1, Cj, MuK, Es, Ucols, od = cd['ie'], cd['V1'], cd['Cj'], cd['MuK'], cd['Es'], cd['Ucols'], cd['od']
    X = {(j, s): np.array([int(Es[s][b].dot(np.array(Iv[j], dtype=object)) % P) for b in AX], dtype=np.int64)
         for j in jset for s in slots}
    loopR0_of = lambda cv, j: int(ie * int(sum(int(cv[b]) * int(MuK[j][b]) for b in AX) % P) % P)
    w_of = lambda cv, a: ((-1) * sum(int(cv[b]) * V1[a][b] for b in AX)) % P
    tail = list(Bset) + ([] if theta_slot is None else [theta_slot])
    total = 0
    for pat in PATTERNS:
        items = []
        for pos in range(5):
            prop = PROP[pos]
            items.append(('B1a', prop) if pat['b1a'] == prop else ('D', od['b0v'][prop]))
            vj = VERT_CHAIN[pos]
            par = 0 if vj == st.lamv else 1
            if vj in jset:
                items.append(('X', vj)); par ^= 1
            items.append(('F', par))
            items.append(('R0', vj) if vj in pat['R0'] else ('R1', vj))
        assert sum(1 for it in items if it[0] in ('X', 'R1', 'B1a')) == len(slots)
        fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
        for sig in itertools.permutations(slots, len(slots)):
            xs, ri = {}, 0
            for it in items:
                if it[0] in ('X', 'R1', 'B1a'):
                    if it[0] == 'X':
                        xs[it[1]] = sig[ri]
                    ri += 1
            ri, odd, sign, coef = 0, 0, 1, 1
            cols, dpos, pair = [], [], None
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
            if coef == 0:
                continue
            perm = list(sig) + tail
            if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                sign = -sign
            if sum(sum(1 for f in fpos if f > d) for d in dpos) % 2:
                sign = -sign
            det = E1.det_with_pair(cols, Ucols, pair, od['A1'])
            total = (total + sign * coef % P * det) % P
    return total


def theta_sum(st, t, jset, slots_all, iv_of_c=None, u=None, w=None):
    """sum over the Theta slot c in slots_all: operator slots = slots_all minus c, Bset = the rest."""
    cd = chain_data(st, t, slots_all)
    Bset = [b for b in range(23) if b not in slots_all]
    tot = 0
    for c in slots_all:
        slots = [a for a in slots_all if a != c]
        if iv_of_c is not None:
            Iv = iv_of_c(c)
            fac = 1
        else:
            Iv = {j: u[j] for j in jset}
            fac = int(np.array(w, dtype=object).dot(st.theta_row(c).astype(object)) % P)
        tot = (tot + fac * chain_sum(st, cd, jset, Iv, slots, Bset, theta_slot=c)) % P
    return tot


def e3theta_value(s, t0, u, w, jset=(1, 2, 3)):
    st = Surplus(Aprime=(0, 1, 2, 3, 4))
    F = contourize(st, s, 8)
    v = theta_sum(st, t0, jset, list(range(8)), u=u, w=w)
    return int(v * F % P * inv(detB(st, t0)) % P)


if __name__ == '__main__':
    t00 = time.time()
    rng = np.random.default_rng(4321)
    u = {j: rng.integers(0, P, 32) for j in range(5)}
    w = np.random.default_rng(8765).integers(0, P, 32)
    if MODE == 'validate':
        # physical E1Theta two ways: C0009_e1theta.omega_theta vs the chain code above with the actual theta-vector
        from C0009_e1theta import A6 as A6v
        out = []
        for (s, t0, jx) in [(3, 5, 1), (4, 7, 1), (5, 5, 2), (2, 6, 4)]:
            st = Surplus(Aprime=A6v[:5])
            F = contourize(st, s, 6)
            ref, _ = st.omega_theta(t0, jx=jx)
            new = theta_sum(st, t0, (jx,), list(A6v),
                            iv_of_c=lambda c: {jx: st.ivec_fast(t0, jx, [st.theta_row(c)], mode='Lambda')})
            rel = 'equal' if ref % P == new % P else ('opposite' if (ref + new) % P == 0 else 'DIFFERENT')
            out.append(dict(s=s, t0=t0, jx=jx, omega_theta=int(ref), chain=int(new), relation=rel))
            print(out[-1], round(time.time() - t00, 1), flush=True)
        json.dump(dict(prime=P, checks=out), open('C0013-e3theta-validate.json', 'w'), indent=1)
        sys.exit(0)
    if MODE == 'time':
        print('E3Theta value', e3theta_value(3, 5, u, w), 'seconds', round(time.time() - t00, 1)); sys.exit(0)
    ss = [int(x) for x in _os.environ.get('SLIST', ','.join(str(i) for i in range(1, 28))).split(',')]
    t0 = int(_os.environ.get('T0', '5'))
    vals = {}
    outf = 'C0013-e3theta-t%d%s.json' % (t0, _os.environ.get('OUTSUF', ''))
    for s in ss:
        vals[s] = e3theta_value(s, t0, u, w)
        print('s', s, 't0', t0, vals[s], round(time.time() - t00, 1), flush=True)
        json.dump(dict(prime=P, family='E3Theta(1,2,3) generic stand-in', patterns=_os.environ.get('PATSUB', 'all'), pinned=True, t0=t0,
                       values={str(k): v for k, v in vals.items()}), open(outf, 'w'), indent=1)
