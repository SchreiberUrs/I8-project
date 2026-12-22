"""C10.1(c) (track C): the E2 sub-sector of the (6,0) sector of Omega o Q^17 for one vertex pair, exactly.
E2(j1, j2): m = 4 skeleton (55 patterns) with external R1 on fields j1 and j2 (n_Theta = 0, 6 slots A6, 17 eps-insertions).
The theta-factor is bilinear in the two external D-vectors: I[Z1, Z2] = int ... (D_{e_Z1} F_j1) ... (D_{e_Z2} F_j2) ...;
with its rank factorization I = C R (rank 8 at generic t), Omega_E2 = sum_k S_side(u_j1 = C[:,k], u_j2 = R[k,:]) with the
S-side of C0010_e2orders (bilinear in (u_j1, u_j2)).  The S-side is t^-3 termwise and the legs O(t^4), so Omega_E2 is
a polynomial with lowest power >= 1: its t^1 coefficient gives a t^-6 term of Omega/det B, its t^2 coefficient t^-5."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import unit, mmod, interp_check
from C0010_e2orders import E2
from C0009_e1 import VERT_CHAIN
from C0009_e1theta import A6
from C0004_bghost import P, inv

JP = tuple(int(x) for x in _os.environ.get('JPAIR', '1,3').split(','))
MODE = _os.environ.get('MODE', 'Lambda')


def imat(st, t, j1, j2, mode):
    base = st.base_fields(t, mode)
    i1, i2 = VERT_CHAIN.index(j1), VERT_CHAIN.index(j2)
    d1 = [st.dfield(base[i1], j1, unit(Z)) for Z in range(32)]
    d2 = [st.dfield(base[i2], j2, unit(Z)) for Z in range(32)]
    M = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        for b in range(32):
            f = list(base); f[i1] = d1[a]; f[i2] = d2[b]
            M[a, b] = st.integrate(f)
    return M


def rankfac(M):
    R, rk = nmod_mat(M.tolist(), P).rref()
    piv = [next(j for j in range(32) if int(R[i, j])) for i in range(rk)]
    C = M[:, piv]
    Rm = np.array([[int(R[i, j]) for j in range(32)] for i in range(rk)], dtype=np.int64)
    assert np.all((mmod(C, Rm) - M) % P == 0)
    return C, Rm


if __name__ == '__main__':
    t0 = time.time()
    st = E2(Aprime=A6[:5])
    NS = int(_os.environ.get('NS_PTS', '18'))
    ts = list(range(2, 2 + NS + 3))
    vals = {}
    for i, t in enumerate(ts):
        M = imat(st, t, JP[0], JP[1], MODE)
        C, R = rankfac(M)
        tot = 0
        for k in range(C.shape[1]):
            u = {JP[0]: C[:, k] % P, JP[1]: R[k] % P}
            a, _ = st.s_side(t, JP, u)
            tot = (tot + a) % P
        vals[t] = tot
        print('t', t, 'Omega_E2', tot, 'rank', C.shape[1], round(time.time() - t0, 1), flush=True)
    co, ok = interp_check(vals, ts[:NS], ts[NS:], 0)
    low = next((e for e, x in enumerate(co) if x), None)
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    Bv = {}
    for t in range(2, 26):
        Uc = [(u_[0] + t * u_[1]) % P for u_ in st.Upar]
        Bv[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())
    Bc, Bok = interp_check(Bv, list(range(2, 22)), list(range(22, 26)), 0)
    vB = next(e for e, x in enumerate(Bc) if x)
    # Laurent of Omega/det B
    lau = {e: c for e, c in enumerate(co) if c}
    out_ = {}
    if lau:
        rem = dict(lau); nmin = min(lau); idd = inv(Bc[vB]); dB = {e: c for e, c in enumerate(Bc) if c}
        for k in range(12):
            e = nmin + k
            q = rem.get(e, 0) % P * idd % P
            if q:
                out_[e - vB] = q
                for de, dc in dB.items():
                    rem[e + de - vB] = (rem.get(e + de - vB, 0) - q * dc) % P
    print('Omega_E2(%d,%d) mode %s polynomial verified' % (JP[0], JP[1], MODE), ok, 'degree', len(co) - 1, 'lowest power', low)
    print('Omega_E2 / det B Laurent (leading terms):', {e: v for e, v in sorted(out_.items()) if e <= -4})
    json.dump(dict(prime=P, jpair=list(JP), mode=MODE, A6=list(A6), verified=ok, coeffs=co, lowest=low, detB_order=vB,
                   laurent_over_detB={str(e): v for e, v in sorted(out_.items())}, seconds=round(time.time() - t0, 1)),
              open('C0010-e2exact-j%d%d%s%s.json' % (JP[0], JP[1], '' if MODE == 'Lambda' else '-' + MODE, L.H.SUF), 'w'), indent=1)
