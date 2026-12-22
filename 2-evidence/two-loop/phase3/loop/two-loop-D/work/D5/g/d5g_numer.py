"""
Track D, INSTR-D-0005 (D5.2; adapted from d4_numer.py). Exact two-loop numerators of the O(g^2) ghost-Pauli/three-form sector
(rules in d4_rules.py) for all 26 graphs with two background gravitons H1 (momentum +k) and H2 (-k).
Base sunset: ghost line A (x -> y), ghost line B (y -> x), three-form line C (x - y); H1, H2 inserted on
vertices x, y or on lines (both on one point = scaleless, omitted).
Kinematics: k = e0; polarizations supported on span(e0, e1, e2, e3) (e3: one explicit strict direction of H').
Loop momenta (family variables)
  l1 = (u1, x11, x12, y1, s, 0, ...),  l2 = (u2, x21, x22, y2, t1, t2, 0, ...)
so the numerator is an exact integer polynomial in 11 variables; the spectator dependence (e4..e10) is
converted to the Gram invariants c11 = s^2, c12 = s t1, c22 = t1^2 + t2^2 (O(7) invariance, checked).
Each graph is routed into the kite family D1 = l1^2, D2 = (l1+k)^2, D3 = l2^2, D4 = (l2+k)^2, D5 = (l1-l2)^2.
Exactness: evaluation mod primes p = 1 mod 4 (i -> sqrt(-1)), Newton interpolation on the simplex lattice,
CRT with a stability check against one extra prime.
Run: (library for d5g_fast.py; its own main is the D4 slow path, unused here)
"""
import numpy as np, sympy as sp, itertools, json, sys, time, hashlib
from math import comb, factorial
from d4_rules import GC, DIM, Lam, Pnu, G4, F3, F4, Hder4, ghost_vertex8, to_int
PRIMES = [1048573, 1048549, 1048517, 1048433, 1048361]
NV = 11
e = np.eye(DIM, dtype=np.int64); k = e[0]
# ---------------- graph list ----------------
SLOTS = ['x', 'y', 'A', 'B', 'C']
def graphs():
    out = []
    for s1 in SLOTS:
        for s2 in SLOTS:
            if s1 == s2 and s1 in ('x', 'y'): continue
            if s1 == s2:
                for order in ((1, 2), (2, 1)): out.append((s1, s2, order))
            else: out.append((s1, s2, None))
    return out
INJ = {1: np.array([0, 0, 1]), 2: np.array([0, 0, -1])}      # momenta in basis (lA, lB, k)
def build(g):
    s1, s2, order = g
    ins = {'x': [], 'y': [], 'A': [], 'B': [], 'C': []}
    if order: ins[s1] = list(order)
    else: ins[s1].append(1); ins[s2].append(2)
    lA = np.array([1, 0, 0]); lB = np.array([0, 1, 0])
    segA = [lA.copy()]
    for h in ins['A']: segA.append(segA[-1] + INJ[h])
    segB = [lB.copy()]
    for h in ins['B']: segB.append(segB[-1] + INJ[h])
    injx = sum((INJ[h] for h in ins['x']), np.zeros(3, int))
    c0 = segB[-1] + injx - segA[0]
    segC = [c0]
    for h in ins['C']: segC.append(segC[-1] + INJ[h])
    injy = sum((INJ[h] for h in ins['y']), np.zeros(3, int))
    assert np.array_equal(segA[-1] + segC[-1] + injy, segB[0]), 'momentum conservation at y'
    return ins, segA, segB, segC
FAM = [np.array(v) for v in ([1, 0, 0], [1, 0, 1], [0, 1, 0], [0, 1, 1], [1, -1, 0])]   # (l1, l2, k) coefficients
def family_map(segs):
    """find (lA, lB) = M (l1, l2) + s k with every segment momentum = +- a family momentum; return M, s, indices"""
    for M in itertools.product([-1, 0, 1], repeat=4):
        Mm = np.array(M).reshape(2, 2)
        if abs(round(np.linalg.det(Mm))) != 1: continue
        for sh in itertools.product([-1, 0, 1], repeat=2):
            T = np.array([[Mm[0, 0], Mm[1, 0], 0], [Mm[0, 1], Mm[1, 1], 0], [sh[0], sh[1], 1]])   # (lA,lB,k)-coeffs -> (l1,l2,k)-coeffs
            idx = [0]*5; ok = True
            for v in segs:
                w = T.T @ v if False else np.array([v[0]*Mm[0, 0] + v[1]*Mm[1, 0], v[0]*Mm[0, 1] + v[1]*Mm[1, 1], v[0]*sh[0] + v[1]*sh[1] + v[2]])
                hit = [j for j, f in enumerate(FAM) if np.array_equal(w, f) or np.array_equal(w, -f)]
                if not hit: ok = False; break
                idx[hit[0]] += 1
            if ok: return Mm, np.array(sh), idx
    raise RuntimeError('no family map')
def degree(ins):
    return 4 + 2*(len(ins['A']) + len(ins['B']) + len(ins['C']))
# ---------------- modular evaluation ----------------
class ModRules:
    def __init__(self, p, H, msign):
        self.p = p; ip = int(sp.sqrt_mod(-1, p)); self.ip = ip
        mm = lambda X: np.mod(to_int(X)[0] + ip*to_int(X)[1], p).astype(np.float64)
        self.Gm = np.array([mm(g) for g in GC])
        self.Lam = np.array([[mm(Lam[n, c]) for c in range(len(F3))] for n in range(DIM)])
        self.Pnu = np.mod(Pnu, p).astype(np.float64)
        self.H = H; self.cache = {}
        self.msign = msign
    def gv(self, label, kap):
        """affine decomposition of the x8 ghost vertex for insertion label (H, momentum kap)"""
        key = ('gv', label)
        if key not in self.cache:
            Hh = self.H[label]; z = np.zeros(DIM, dtype=np.int64)
            V0 = ghost_vertex8(z, kap, Hh); Va = [ghost_vertex8(e[a], kap, Hh) - V0 for a in range(DIM)]
            mm = lambda X: np.mod(to_int(X)[0] + self.ip*to_int(X)[1], self.p).astype(np.float64)
            self.cache[key] = (mm(V0), np.array([mm(X) for X in Va]))
        return self.cache[key]
    def lamH(self, label):
        """x2 Pauli-H vertex: sum_nu p_nu (trH Lam^nu - msign LamH^nu), LamH^nu_c = sum_A (Hder Pnu[nu])_{Ac} Gamma^A"""
        key = ('lh', label)
        if key not in self.cache:
            Hh = self.H[label]; Hd = Hder4(Hh)
            LH = np.einsum('nAc,Aij->ncij', np.einsum('AB,nBc->nAc', Hd, Pnu).astype(complex), G4)
            tot = np.trace(Hh)*Lam - self.msign*LH
            R, I = to_int(tot)
            self.cache[key] = np.mod(R + self.ip*I, self.p).astype(np.float64)
        return self.cache[key]
    def vC(self, label):
        """x2 C-line insertion operator on 4-forms: trH 1 - 2 Hder"""
        key = ('vc', label)
        if key not in self.cache:
            Hh = self.H[label]; V = np.trace(Hh)*np.eye(len(F4), dtype=np.int64) - 2*Hder4(Hh)
            self.cache[key] = np.mod(V, self.p).astype(np.float64)
        return self.cache[key]
def evaluate(rules, ins, segA, segB, segC, MAP, pts):
    """numerator values mod p at a batch of points (B x NV integer array)"""
    p = rules.p; B = len(pts)
    l1 = np.zeros((B, DIM), dtype=np.int64); l2 = np.zeros((B, DIM), dtype=np.int64)
    l1[:, 0], l1[:, 1], l1[:, 2], l1[:, 3], l1[:, 4] = pts[:, 0], pts[:, 2], pts[:, 3], pts[:, 6], pts[:, 8]
    l2[:, 0], l2[:, 1], l2[:, 2], l2[:, 3], l2[:, 4], l2[:, 5] = pts[:, 1], pts[:, 4], pts[:, 5], pts[:, 7], pts[:, 9], pts[:, 10]
    Mm, sh, _ = MAP
    lA = Mm[0, 0]*l1 + Mm[0, 1]*l2 + sh[0]*k; lB = Mm[1, 0]*l1 + Mm[1, 1]*l2 + sh[1]*k
    mom = lambda v: v[0]*lA + v[1]*lB + v[2]*k
    def red(X): return np.mod(X, p)
    def sl(q): return red(np.einsum('bn,nij->bij', np.mod(q, p).astype(np.float64), rules.Gm))
    def line(segs, labels):
        M = sl(mom(segs[0]))
        for j, lab in enumerate(labels):
            V0, Va = rules.gv(lab, INJ_VEC[lab])
            q = np.mod(mom(segs[j]), p).astype(np.float64)
            V = red(V0[None] + np.einsum('bn,nij->bij', q, Va))
            M = red(np.matmul(V, M))
            M = red(np.matmul(sl(mom(segs[j+1])), M))
        return M
    SA = line(segA, ins['A']); SB = line(segB, ins['B'])
    pC0 = np.mod(mom(segC[0]), p).astype(np.float64); pCl = np.mod(mom(segC[-1]), p).astype(np.float64)
    def pauli(pv, labels):
        L = rules.lamH(labels[0]) if labels else rules.Lam
        return red(np.einsum('bn,ncij->bcij', pv, L))
    Mx = pauli(pC0, ins['x']); My = pauli(pCl, ins['y'])
    T = red(np.matmul(Mx, SB[:, None])); U = red(np.matmul(My, SA[:, None]))
    nc = len(F3)
    if not ins['C']:
        val = np.einsum('bcij,bcji->b', T, U)
        return np.mod(val, p).astype(np.int64)
    Z = red(np.matmul(T.reshape(B, nc, 1024), U.transpose(0, 1, 3, 2).reshape(B, nc, 1024).transpose(0, 2, 1)))
    def Pm(pv): return red(np.einsum('bn,nAc->bAc', pv, rules.Pnu))
    Wt = None
    for j, lab in enumerate(ins['C']):
        pa = np.mod(mom(segC[j]), p).astype(np.float64); pb = np.mod(mom(segC[j+1]), p).astype(np.float64)
        Pa, Pb = Pm(pa), Pm(pb)
        VPb = red(np.matmul(rules.vC(lab)[None], Pb))
        W = red(np.matmul(Pa.transpose(0, 2, 1), VPb))
        Wt = W if Wt is None else red(np.matmul(Wt, W))
    val = np.sum(np.mod(Wt.astype(np.int64)*Z.astype(np.int64), p), axis=(1, 2))
    return np.mod(val, p).astype(np.int64)
INJ_VEC = {1: k, 2: -k}
# ---------------- simplex-lattice interpolation ----------------
def simplex(d, n=NV):
    pts = []
    def rec(prefix, left, dims):
        if dims == 1:
            for t in range(left + 1): pts.append(prefix + [t])
            return
        for t in range(left + 1): rec(prefix + [t], left - t, dims - 1)
    rec([], d, n)
    return [tuple(x) for x in pts]
def stirling1_table(d):
    s = [[0]*(d+1) for _ in range(d+1)]; s[0][0] = 1
    for m in range(1, d+1):
        for j in range(1, m+1): s[m][j] = s[m-1][j-1] - (m-1)*s[m-1][j]      # signed Stirling numbers of the first kind
    return s
def interpolate(vals, d, p):
    """vals: dict point->value mod p on the degree-d simplex lattice; returns dict monomial exponent -> coeff mod p"""
    f = dict(vals)
    for ax in range(NV):                       # forward differences along each axis (Newton coefficients)
        for base in [q for q in f if q[ax] == 0]:
            T = d - (sum(base))
            line = [f[base[:ax] + (t,) + base[ax+1:]] for t in range(T + 1)]
            # in-place forward difference table: entry t <- Delta^t f(base)
            cur = line[:]
            out = [cur[0]]
            for t in range(1, T + 1):
                cur = [(cur[i+1] - cur[i]) % p for i in range(len(cur) - 1)]
                out.append(cur[0])
            for t in range(T + 1): f[base[:ax] + (t,) + base[ax+1:]] = out[t]
    S = stirling1_table(d); invf = [pow(factorial(m), -1, p) for m in range(d+1)]
    g = dict(f)
    for ax in range(NV):                       # binomial basis -> monomial basis along each axis
        for base in [q for q in g if q[ax] == 0]:
            T = d - sum(base)
            line = [g[base[:ax] + (t,) + base[ax+1:]] for t in range(T + 1)]
            out = [0]*(T + 1)
            for m in range(T + 1):
                if line[m] == 0: continue
                cm = line[m]*invf[m] % p
                for j in range(m + 1): out[j] = (out[j] + cm*S[m][j]) % p
            for t in range(T + 1): g[base[:ax] + (t,) + base[ax+1:]] = out[t]
    return {m: v for m, v in g.items() if v}
def crt_sym(residues, mods):
    x, M = 0, 1
    for r, m in zip(residues, mods):
        t = ((r - x)*pow(M, -1, m)) % m; x, M = x + M*t, M*m
    return x - M if x > M//2 else x
def spectator_to_gram(poly):
    """poly over (u1,u2,x11,x12,x21,x22,y1,y2,s,t1,t2) -> poly over (...,y1,y2,c11,c12,c22), exact (O(7) invariance)"""
    from collections import defaultdict
    groups = defaultdict(dict)
    for m, c in poly.items(): groups[m[:8]][m[8:]] = c
    out = {}
    for head, sub in groups.items():
        sub = dict(sub)
        while sub:
            # highest t2 power first: s^a t1^b t2^cc  <->  c11^((a-b)/2) c12^b c22^(cc/2)
            (a, b, cc) = max(sub, key=lambda z: (z[2], z[0] + z[1] + z[2]))
            coef = sub[(a, b, cc)]
            assert cc % 2 == 0 and (a - b) % 2 == 0 and a >= b, ('not O(7)-invariant', head, (a, b, cc))
            i, j, l = (a - b)//2, b, cc//2
            for r in range(l + 1):          # c11^i c12^j c22^l = s^(2i+j) t1^j sum_r C(l,r) t1^(2r) t2^(2(l-r))
                key = (2*i + j, j + 2*r, 2*(l - r))
                sub[key] = sub.get(key, 0) - coef*comb(l, r)
                if sub[key] == 0: del sub[key]
            out[head + (i, j, l)] = coef
    return out
def case_H(name):
    rng = np.random.default_rng({'gauge1': 11, 'gauge2': 22, 'control': 33, 'mutation': 11}[name])
    blk = lambda: (lambda R: np.pad(R + R.T, ((0, DIM - 3), (0, DIM - 3))))(rng.integers(-2, 3, (3, 3)))
    zeta = np.zeros(DIM, dtype=np.int64); zeta[:3] = rng.integers(-2, 3, 3)
    H1g = np.outer(k, zeta) + np.outer(zeta, k)
    H2 = blk()
    if name == 'control': return {1: blk(), 2: H2}, 1
    return {1: H1g, 2: H2}, (-1 if name == 'mutation' else 1)
if __name__ == '__main__':
    name = sys.argv[1]; H, msign = case_H(name)
    only_vertex = (name == 'mutation')
    t0 = time.time(); results = {}
    rules = {p: ModRules(p, H, msign) for p in PRIMES}
    for g in graphs():
        ins, segA, segB, segC = build(g)
        if only_vertex and not (ins['x'] or ins['y']): continue
        MAP = family_map(segA + segB + segC)
        d = degree(ins); pts = simplex(d); P = np.array(pts, dtype=np.int64)
        per = []
        for p in PRIMES:
            vals = []
            for i0 in range(0, len(P), 120):
                vals.append(evaluate(rules[p], ins, segA, segB, segC, MAP, P[i0:i0+120]))
            vals = np.concatenate(vals)
            per.append(interpolate({pt: int(v) for pt, v in zip(pts, vals)}, d, p))
        keys = set().union(*[set(x) for x in per])
        poly, poly_m = {}, {}
        for m in keys:
            res = [x.get(m, 0) for x in per]
            poly[m] = crt_sym(res, PRIMES); poly_m[m] = crt_sym(res[:-1], PRIMES[:-1])
        assert poly == poly_m, 'CRT not stable'
        poly = {m: c for m, c in poly.items() if c}
        gram = spectator_to_gram(poly)
        key = '%s|%s|%s' % g
        results[key] = dict(index=MAP[2], sign=(-1)**(len(ins['A']) + len(ins['B']) + len(ins['C'])),
                            scale=[8**(len(ins['A']) + len(ins['B'])), 2**len(ins['C']), 2**(len(ins['x']) + len(ins['y']))],
                            map=[MAP[0].tolist(), MAP[1].tolist()], degree=d, nterms=len(gram),
                            poly=[[list(m), str(c)] for m, c in sorted(gram.items())])
        print(key, 'deg', d, 'index', MAP[2], 'terms', len(gram), 'maxbits', max((abs(int(c)).bit_length() for c in gram.values()), default=0), f'{time.time()-t0:.0f}s', flush=True)
    canon = json.dumps(dict(case=name, H={str(a): H[a].tolist() for a in H}, msign=msign, graphs=results), sort_keys=True)
    open(f'd5g_numer_{name}.json', 'w').write(canon)
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
