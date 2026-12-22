"""
Track D, INSTR-D-0005 (D5.2; adapted from d4_fast.py, 11 loop variables). Fast exact numerator generator for the ghost-Pauli/three-form sector.
Same graphs, routing, interpolation and CRT as d4_numer.py; the three-form kernels are evaluated through
the Clifford identities checked in d4_cliff_check.py:
  Gamma(Pi(p) w) = (1/2)(p^2 Y - pslash Y pslash)         [pi]
  Gamma(V w)     = (1/2) sum_ab H_ab Gamma^a Y Gamma^b      [v]   (C-line insertion, V = trH/2 - Hder)
  Gamma(Vt w)    = (1/4)(trH Y + sum_ab H_ab Gamma^a Y Gamma^b)   [vt]  (Pauli-H vertex; mutation: (1/4)(3trH Y - sum ...))
and  sum_{A,D} Gamma^A X Gamma^D K_{AD} = sum_B Gamma(L e_B) X Gamma(R e_B)  for K = L R^T,
with  sum_B (a Gamma^B b) X (c Gamma^B d) = a F4(b X c) d,  F4(Y) = sum_B Gamma^B Y Gamma^B (1024 x 1024, exact).
Integer scalings: pi x2, v x2, vt x4, ghost vertex x8 (recorded per graph).
Polarizations are sparse integer matrices on span(e0, e1, e2) (fewer Clifford terms; any polarization is a valid test).
Exactness: Newton interpolation mod two primes, CRT, then the integer polynomial is verified against direct evaluation
mod a third prime at 64 random integer points per graph.
Run: python3 -B d5g_fast.py CASE     (CASE gaugeH for D5.2; gauge1 etc. as in D4)
"""
import numpy as np, sympy as sp, json, sys, time, hashlib
from d4_rules import GC, DIM, G4, ghost_vertex8, to_int
src = open('d5g_numer.py').read().rsplit("if __name__ == '__main__':", 1)[0]
exec(src)
def sym(i, j, c=1):
    M = np.zeros((DIM, DIM), dtype=np.int64); M[i, j] += c; M[j, i] += c
    if i == j: M[i, j] -= c
    return M
def case_H2(name):
    def gauge(z):
        zeta = np.zeros(DIM, dtype=np.int64); zeta[:len(z)] = z
        return np.outer(k, zeta) + np.outer(zeta, k)
    # chosen so that no reflection e_i -> -e_i (i = 1, 2; both schemes are O(W)- and O(11)-reflection invariant)
    # flips the sign of exactly one of H1, H2 (otherwise the two-point function vanishes trivially)
    if name in ('gauge1', 'mutation'): return {1: gauge([0, 1, 0]), 2: sym(0, 1) + sym(2, 2)}, (-1 if name == 'mutation' else 1)
    if name == 'gauge2': return {1: gauge([1, 0, 1]), 2: sym(0, 2) + sym(1, 1)}, 1
    if name == 'control': return {1: sym(1, 2) + sym(0, 0), 2: sym(1, 2) + sym(1, 1)}, 1
    # D5.2: gauge pair with the gauge vector in the strict spectator direction e3 (H'); e3 explicit in the loop variables.
    # Surviving components: H1_{03} H2_{03} (even in every reflection); H1_{03} H2_{11} is reflection-odd and drops.
    if name == 'gaugeH': return {1: gauge([0, 0, 0, 1]), 2: sym(0, 3) + sym(1, 1)}, 1
class Fast:
    def __init__(self, p, H, msign):
        self.p = p; ip = int(sp.sqrt_mod(-1, p)); self.ip = ip
        self.mm = lambda X: np.mod(to_int(X)[0] + ip*to_int(X)[1], p).astype(np.float64)
        self.Gm = np.array([self.mm(g) for g in GC])
        F = np.zeros((1024, 1024), dtype=np.int64); Fi = np.zeros((1024, 1024), dtype=np.int64)
        for B in range(len(G4)):
            R, I = to_int(G4[B]); RT, IT = R.T, I.T
            # kron(G, G^T) with complex entries: (R + iI) x (RT + i IT)
            F += np.kron(R, RT) - np.kron(I, IT); Fi += np.kron(R, IT) + np.kron(I, RT)
        self.F4T = np.mod(F + ip*Fi, p).T.astype(np.float64)       # vec(F4(Y)) = vec(Y) @ F4T (row-major vec)
        self.H = H; self.msign = msign; self.cache = {}
        self.Hterms = {lab: [(int(H[lab][a, b]), a, b) for a in range(DIM) for b in range(DIM) if H[lab][a, b]] for lab in H}
        from d4_rules import Lam, Pnu, Hder4, F3
        R, I_ = to_int(Lam.reshape(DIM, -1)); self.Lam2 = np.mod(R + ip*I_, p).astype(np.float64)       # (11, 165*1024)
        self.Pnu2 = np.mod(Pnu.reshape(DIM, -1), p).astype(np.float64)                                    # (11, 330*165)
        self.nc = len(F3); self.nA = Pnu.shape[1]
        self.HPnu = {}; self.LamH = {}
        for lab in H:
            Hd = Hder4(H[lab])
            HP = np.einsum('AB,nBc->nAc', Hd, Pnu)
            self.HPnu[lab] = np.mod(HP.reshape(DIM, -1), p).astype(np.float64)
            LH = np.einsum('nAc,Aij->ncij', HP.astype(complex), G4)
            tot = np.trace(H[lab])*Lam - msign*LH                                                         # x2 Pauli-H (3-form path)
            R, I_ = to_int(tot.reshape(DIM, -1)); self.LamH[lab] = np.mod(R + ip*I_, p).astype(np.float64)
    def gv(self, label, kap):
        key = ('gv', label)
        if key not in self.cache:
            Hh = self.H[label]; z = np.zeros(DIM, dtype=np.int64)
            V0 = ghost_vertex8(z, kap, Hh); Va = [ghost_vertex8(e[a], kap, Hh) - V0 for a in range(DIM)]
            self.cache[key] = (self.mm(V0), np.array([self.mm(X) for X in Va]))
        return self.cache[key]
def evaluate_fast(F, ins, segA, segB, segC, MAP, pts):
    p = F.p; B = len(pts)
    red = lambda X: np.mod(X, p)
    l1 = np.zeros((B, DIM), dtype=np.int64); l2 = np.zeros((B, DIM), dtype=np.int64)
    l1[:, 0], l1[:, 1], l1[:, 2], l1[:, 3], l1[:, 4] = pts[:, 0], pts[:, 2], pts[:, 3], pts[:, 6], pts[:, 8]
    l2[:, 0], l2[:, 1], l2[:, 2], l2[:, 3], l2[:, 4], l2[:, 5] = pts[:, 1], pts[:, 4], pts[:, 5], pts[:, 7], pts[:, 9], pts[:, 10]
    Mm, sh, _ = MAP
    lA = Mm[0, 0]*l1 + Mm[0, 1]*l2 + sh[0]*k; lB = Mm[1, 0]*l1 + Mm[1, 1]*l2 + sh[1]*k
    mom = lambda v: v[0]*lA + v[1]*lB + v[2]*k
    def sl(q): return red(np.einsum('bn,nij->bij', np.mod(q, p).astype(np.float64), F.Gm))
    def line(segs, labels):
        M = sl(mom(segs[0]))
        for j, lab in enumerate(labels):
            V0, Va = F.gv(lab, INJ_VEC[lab])
            q = np.mod(mom(segs[j]), p).astype(np.float64)
            V = red(V0[None] + np.einsum('bn,nij->bij', q, Va))
            M = red(np.matmul(sl(mom(segs[j+1])), red(np.matmul(V, M))))
        return M
    SA = line(segA, ins['A']); SB = line(segB, ins['B'])
    I = np.broadcast_to(np.eye(32), (B, 32, 32))
    one = np.ones(B, dtype=np.int64)
    def pi_terms(q):
        q = mom(q); q2 = np.mod(np.einsum('bn,bn->b', q, q), p).astype(np.int64); qs = sl(q)
        return [(q2, None, None), ((p - 1)*one, qs, qs)]
    def v_terms(lab):                                  # x2:  sum H_ab Gamma^a Y Gamma^b
        return [(np.mod(c, p)*one, F.Gm[a], F.Gm[b]) for c, a, b in F.Hterms[lab]]
    def vt_terms(lab):                                 # x4:  c0 trH Y + s sum H_ab Gamma^a Y Gamma^b
        tr = int(np.trace(F.H[lab])); c0, s = (1, 1) if F.msign == 1 else (3, -1)
        return [(np.mod(c0*tr, p)*one, None, None)] + [(np.mod(s*c, p)*one, F.Gm[a], F.Gm[b]) for c, a, b in F.Hterms[lab]]
    def mul(X, Y):
        if X is None: return Y
        if Y is None: return X
        return red(np.matmul(X, Y))
    def compose(outer, inner):                         # outer o inner
        return [(np.mod(cu*ct, p), mul(Lu, Lt), mul(Rt, Ru)) for cu, Lu, Ru in outer for ct, Lt, Rt in inner]
    left = pi_terms(segC[0])
    if ins['x']: left = compose(vt_terms(ins['x'][0]), left)
    right = [(one, None, None)]
    for j, lab in enumerate(ins['C']):
        right = compose(v_terms(lab), right)
        right = compose(pi_terms(segC[j+1]), right)
    if ins['y']: right = compose(vt_terms(ins['y'][0]), right)
    # vectorised over all (left, right) term pairs: value = sum_{t,u} c_t c_u tr[F4(R_t S_B L_u) R_u S_A L_t]
    def stack(M): return I if M is None else M
    nt, nu = len(left), len(right)
    X = np.stack([red(np.matmul(stack(Rt), SB)) for ct, Lt, Rt in left])           # R_t S_B      (nt,B,32,32)
    Y = np.stack([red(np.matmul(stack(Ru), SA)) for cu, Lu, Ru in right])          # R_u S_A      (nu,B,32,32)
    Lu = np.stack([np.broadcast_to(stack(Lu_), (B, 32, 32)) for cu, Lu_, Ru in right])
    Lt = np.stack([np.broadcast_to(stack(Lt_), (B, 32, 32)) for ct, Lt_, Rt in left])
    ct = np.stack([c for c, _, _ in left]); cu = np.stack([c for c, _, _ in right])
    val = np.zeros(B, dtype=np.int64)
    for t in range(nt):
        Z = red(np.matmul(X[t][None], Lu))                                          # (nu,B,32,32)
        W = red(np.matmul(Y, Lt[t][None]))                                          # (nu,B,32,32)
        FZ = red(Z.reshape(nu*B, 1024) @ F.F4T).reshape(nu, B, 1024)
        tr = np.mod(np.einsum('ubk,ubk->ub', FZ, W.transpose(0, 1, 3, 2).reshape(nu, B, 1024)), p).astype(np.int64)
        cc = np.mod(ct[t][None]*cu, p)
        val = np.mod(val + np.sum(np.mod(cc*tr, p), axis=0), p)
    return val
def scale_of(ins):
    """integer S with stored numerator = S x true i-stripped numerator.
    pi x2 each, C-line insertion v x2, Pauli-H vt x4, ghost vertex x8."""
    ng = len(ins['A']) + len(ins['B']); nv = len(ins['x']) + len(ins['y']); nC = len(ins['C'])
    return 2**(1 + nC) * 2**nC * 4**nv * 8**ng          # pi x2 (1 + nC of them), v x2, vt x4, ghost x8
if __name__ == '__main__':
    PRIMES[:] = [1048573, 1048549]                       # CRT over two primes; third prime checks sampled points
    P3 = 1048517
    name = sys.argv[1]; H, msign = case_H2(name)
    only_vertex = (name == 'mutation')
    t0 = time.time(); results = {}
    Fs = {p: Fast(p, H, msign) for p in PRIMES + [P3]}
    rngc = np.random.default_rng(99)
    for g in graphs():
        ins, segA, segB, segC = build(g)
        if only_vertex and not (ins['x'] or ins['y']): continue
        MAP = family_map(segA + segB + segC)
        d = degree(ins); pts = simplex(d); P = np.array(pts, dtype=np.int64)
        per = []
        for p in PRIMES:
            vals = np.concatenate([evaluate_fast(Fs[p], ins, segA, segB, segC, MAP, P[i0:i0+256]) for i0 in range(0, len(P), 256)])
            per.append(interpolate({pt: int(v) for pt, v in zip(pts, vals)}, d, p))
        keys = set().union(*[set(x) for x in per])
        poly = {m: crt_sym([x.get(m, 0) for x in per], PRIMES) for m in keys}
        poly = {m: c for m, c in poly.items() if c}
        # verification: the reconstructed integer polynomial must reproduce direct evaluations mod a third prime
        test = rngc.integers(-4, 5, (64, NV))
        direct = evaluate_fast(Fs[P3], ins, segA, segB, segC, MAP, test)
        for row, dv in zip(test, direct):
            v = 0
            for m, c in poly.items():
                t = c
                for xi, ei in zip(row, m):
                    if ei: t *= int(xi)**ei
                v += t
            assert (v - int(dv)) % P3 == 0, 'third-prime check failed'
        gram = spectator_to_gram(poly)
        key = '%s|%s|%s' % g
        results[key] = dict(index=MAP[2], sign=(-1)**(len(ins['A']) + len(ins['B']) + len(ins['C'])), scale=scale_of(ins),
                            map=[MAP[0].tolist(), MAP[1].tolist()], degree=d, nterms=len(gram),
                            poly=[[list(m), str(c)] for m, c in sorted(gram.items())])
        print(key, 'deg', d, 'index', MAP[2], 'terms', len(gram), 'maxbits', max((abs(int(c)).bit_length() for c in gram.values()), default=0), f'{time.time()-t0:.0f}s', flush=True)
    canon = json.dumps(dict(case=name, H={str(a): H[a].tolist() for a in H}, msign=msign, graphs=results), sort_keys=True)
    open(f'd5g_numer_{name}.json', 'w').write(canon)
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
