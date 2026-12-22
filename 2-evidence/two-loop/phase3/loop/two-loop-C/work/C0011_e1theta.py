"""C9.2 (track C): the E1 sub-sector of the (m, n_Theta) = (5, 1) sector of Omega o Q^17, exactly, for one external vertex.

Omega o Q^17 = Omega^{[17 r-insertions]}: the r-Berezin needs 6 r's from the 5 operators' r's and the regulator's
(r theta) (C0008_susyward; parity rule C0009_parity: K = 6 even, allowed).  Sub-sector E1Theta(j): the m = 4 skeleton
(55 patterns) with the external R0 at vertex j replaced by the external R1 (r D_v on field j), plus one regulator row
Theta_c = (r theta)|_{r = slot c} at the closing point.  Slots A6 (6 directions of R_lbar), B = the other 17.
For each c in A6: the 5 operator slots are A6 \\ {c}; sign = E1 sign with permutation (assignment, B, c).
Theta-integral: I^{(j)}_Z(c) = int Psi..(D_{e_Z} F_j)..Lambda (Theta_c.theta), by linearity in v (C0009 ivec_fast,
checked against the direct evaluation).
By C9.1(a) every term of the S-side is O(t^-2) (C0009_e1orders) and the leg factor O(t^4), so Omega_E1Theta(t) is a
polynomial with lowest power >= 2, and the t^-5 coefficient of Omega/det B is Omega_2 / B_7.
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, Kof, interp_check
from C0009_e1 import E1, VERT_CHAIN
from C0004_bghost import P, inv, C

A6 = tuple(int(x) for x in _os.environ.get('A6', '1,2,3,4,5,6').split(','))
JX = int(_os.environ.get('JX', '1'))


MODE = _os.environ.get('MODE', 'Lambda')


class E1T(E1):
    def lambda_terms(self, t, mode):
        # extra control fields with more theta-insertions (C9.2 controls):
        #   exact4: Q[(w.lam) (y1.th)(y2.th)(y3.th)(y4.th) Psi_0(lam_star)]   (Q-exact, even)
        #   phys3 : q_v1 q_v2 q_v3 Psi_0(lambda(t))                           (Q-closed, odd*... even after 3 q's? see parity)
        if mode not in ('exact4', 'phys3'):
            return super().lambda_terms(t, mode)
        lam = self.lam(t)
        j0 = self.lamv
        Kp = Kof(self.p_low[j0])
        r4 = np.random.default_rng(8080)
        y4 = r4.integers(0, P, 32)
        if mode == 'exact4':
            wl = int(np.dot(self.w.astype(object), lam.astype(object)) % P)
            c, rows, M = self.leg32(j0, self.lam_star)
            srow = mmod(lam.reshape(1, 32), ((-inv(2)) * Kp) % P).reshape(32)
            return self.apply_lin(c * wl % P, [yy % P for yy in self.y] + [y4] + list(rows), M, lam % P, srow)
        c, rows, M = self.leg32(j0, lam)
        terms = [(c, list(rows), M)]
        for k in range(3):
            v = r4.integers(0, P, 32)
            srow = mmod(v.reshape(1, 32), (inv(2) * Kp) % P).reshape(32)
            new = []
            for (cc, rr, MM) in terms:
                new += self.apply_lin(cc, rr, MM, v % P, srow)
            terms = new
        return terms

    def theta_row(self, c):
        return mmod(self.rbasis[c].reshape(1, 32), C % P).reshape(32)

    def ivec_fast(self, t, j, extra_rows, mode='Lambda'):
        base = self.base_fields(t, mode)
        idx = VERT_CHAIN.index(j)
        Kp = Kof(self.p_low[j])
        tail = [[(1, list(extra_rows), np.zeros((32, 32), dtype=np.int64))]] if extra_rows else []
        out = np.zeros(32, dtype=object)
        for (c0, rows, M) in base[idx]:                    # sum over the terms of field j (multi-term Lambda allowed)
            r = len(rows)

            def J(rws):
                f = list(base)
                f[idx] = [(1, rws, M)]
                return self.integrate(f + tail)
            for i in range(r):
                Ji = J([rows[k] for k in range(r) if k != i])
                if Ji:
                    out = (out + ((-1) ** i) * c0 * Ji * rows[i].astype(object)) % P
            Japp = np.array([J(list(rows) + [unit(Y)]) for Y in range(32)], dtype=object)
            Mt = ((M.astype(object) + ((-inv(2)) * Kp).astype(object)) % P)
            out = (out + ((-1) ** r) * c0 * Mt.dot(Japp)) % P
        return np.array(out, dtype=np.int64)

    def ivec_slow(self, t, j, extra_rows, mode='Lambda'):
        base = self.base_fields(t, mode)
        idx = VERT_CHAIN.index(j)
        tail = [[(1, list(extra_rows), np.zeros((32, 32), dtype=np.int64))]] if extra_rows else []
        out = np.zeros(32, dtype=np.int64)
        for Z in range(32):
            f = list(base)
            f[idx] = self.dfield(base[idx], j, unit(Z))
            out[Z] = self.integrate(f + tail)
        return out

    def omega_theta(self, t, jx=JX):
        Bset = [b for b in range(23) if b not in A6]
        tot = 0
        n = 0
        for c in A6:
            slots = [a for a in A6 if a != c]
            iv = self.ivec_fast(t, jx, [self.theta_row(c)], mode=MODE)
            v, nt = self.omega(t, jxs=(jx,), slots=slots, Bset=Bset, theta_slot=c, ivec_fn=lambda j: iv)
            tot = (tot + v) % P
            n += nt
        return tot, n


if __name__ == '__main__':
    t0 = time.time()
    st = E1T(Aprime=A6[:5])
    if len(sys.argv) > 2 and sys.argv[2] == 'check':
        ok = []
        for j in range(5):
            for rowsx in ([], [st.theta_row(A6[0])]):
                a = st.ivec_fast(5, j, rowsx); b = st.ivec_slow(5, j, rowsx)
                ok.append(bool(np.all((a - b) % P == 0)))
                print('ivec_fast == ivec_slow  j', j, 'Theta' if rowsx else 'plain', ok[-1], 'nonzero', int(np.count_nonzero(a)), flush=True)
        json.dump(dict(prime=P, checks=ok), open('C0009-ivec-check%s.json' % L.H.SUF, 'w'))
        sys.exit(0)
    NS = int(_os.environ.get('NS_PTS', '40'))
    ts = list(range(2, 2 + NS + 4))
    vals = {}
    for i, t in enumerate(ts):
        vals[t], n = st.omega_theta(t)
        if i % 4 == 0:
            print('t', t, 'Omega_E1Theta', vals[t], 'terms', n, round(time.time() - t0, 1), flush=True)
    co, ok = interp_check(vals, ts[:NS], ts[NS:], 0)
    low = next((e for e, x in enumerate(co) if x), None)
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    Bv = {}
    for t in ts[:24]:
        Uc = [(u[0] + t * u[1]) % P for u in st.Upar]
        Bv[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())
    Bc, Bok = interp_check(Bv, ts[:20], ts[20:24], 0)
    vB = next(e for e, x in enumerate(Bc) if x)
    tm5 = co[2] * inv(Bc[7]) % P if (len(co) > 2 and vB == 7) else None
    print('Omega_E1Theta(jx=%d) polynomial verified' % JX, ok, 'degree', len(co) - 1, 'lowest power', low,
          ' coefficients t^0..t^3:', co[:4])
    print('det B order', vB, ' => t^-5 coefficient of Omega_E1Theta / det B:', tm5,
          ' (more singular terms present:', any(co[e] for e in range(min(2, len(co)))), ')')
    json.dump(dict(prime=P, A6=list(A6), jx=JX, mode=MODE, lbseed=_os.environ.get('LBSEED', '424242'), verified=ok, coeffs=co, lowest=low, detB_order=vB, detB_verified=Bok,
                   tminus5_over_detB=tm5, seconds=round(time.time() - t0, 1)),
              open('C0009-e1theta-jx%d%s%s.json' % (JX, _os.environ.get('OUTSUF', ''), L.H.SUF), 'w'), indent=1)
