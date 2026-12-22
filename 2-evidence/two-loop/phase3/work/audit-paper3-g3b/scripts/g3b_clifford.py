"""G3b audit (G3b.4): independent check of the four-particle Ward-line kinematics in the full 11D Clifford algebra.
Builds real 32x32 Majorana gamma matrices for signature (-,+^10) by search over tensor products, embeds the five
A13 fixtures (and Lorentz-rotated copies spread over all eight tangent directions) and checks:
  null, conservation, symmetry of the charge pairing C pslash, one-leg ranks 16, diagonal rank 32 (injectivity),
  isotropy, transverse Spin(3) commuting with every pslash and preserving C; a collinear quartet as negative control.
Then checks the Chevalley/Fock fact used to pass from 'Lagrangian' to 'joint kernel is a line' on random rational
Lagrangians of split quadratic spaces of dimension 2n (n=2..7) in the exterior-algebra spin module.
Usage: python3 -B g3b_clifford.py <A0015-ward-line.json> <out.json>
"""
import sys, json, random, itertools
from fractions import Fraction as Fr

# ---------- dense small-matrix helpers over Fractions ----------
def mat(n, m, f=lambda i, j: 0): return [[Fr(f(i, j)) for j in range(m)] for i in range(n)]
def mul(A, B):
    Bt = list(zip(*B)); return [[sum(a*b for a, b in zip(r, c) if a and b) for c in Bt] for r in A]
def addm(*terms):
    n, m = len(terms[0][1]), len(terms[0][1][0])
    return [[sum(c*M[i][j] for c, M in terms) for j in range(m)] for i in range(n)]
def T(A): return [list(r) for r in zip(*A)]
def kron(A, B): return [[a*b for a in ra for b in rb] for ra in A for rb in B]
def iszero(A): return all(x == 0 for r in A for x in r)
def rank(rows):
    rows = [dict((j, Fr(v)) for j, v in enumerate(r) if v) for r in rows]; piv = {}
    for row in rows:
        while row:
            j = min(row); c = row[j]
            if j not in piv: piv[j] = {k: v/c for k, v in row.items()}; break
            for k, v in piv[j].items():
                row[k] = row.get(k, 0) - c*v
                if row[k] == 0: del row[k]
    return len(piv)
I2 = [[1, 0], [0, 1]]; X = [[0, 1], [1, 0]]; Z = [[1, 0], [0, -1]]; E = [[0, 1], [-1, 0]]
names = {'I': I2, 'X': X, 'Z': Z, 'E': E}
def prod(word):
    M = [[Fr(1)]]
    for ch in word: M = kron(M, [[Fr(x) for x in r] for r in names[ch]])
    return M
words = [''.join(w) for w in itertools.product('IXZE', repeat=5) if ''.join(w) != 'IIIII']
def anticommute(a, b):  # Pauli-type words: sign of commutation from per-site anticommuting pairs
    s = 0
    for x, y in zip(a, b):
        if x != 'I' and y != 'I' and x != y: s += 1
    return s % 2 == 1
# search: one antisymmetric (odd # of E) + 10 symmetric, mutually anticommuting
def search():
    odd = [w for w in words if w.count('E') % 2 == 1]
    even = [w for w in words if w.count('E') % 2 == 0]
    for g0 in odd:
        cands = [w for w in even if anticommute(w, g0)]
        chosen = []
        def bt(start):
            if len(chosen) == 10: return True
            for i in range(start, len(cands)):
                w = cands[i]
                if all(anticommute(w, c) for c in chosen):
                    chosen.append(w)
                    if bt(i + 1): return True
                    chosen.pop()
            return False
        if bt(0): return [g0] + chosen
    raise RuntimeError('no rep')
W = search()
G = [prod(w) for w in W]                     # G[0]=gamma^0 (square -1, antisymmetric), G[1..10] (square +1, symmetric)
eta = [-1] + [1]*10
one = mat(32, 32, lambda i, j: int(i == j))
clifford_ok = all(addm((1, mul(G[a], G[b])), (1, mul(G[b], G[a]))) == addm((2*eta[a]*(a == b), one)) for a in range(11) for b in range(11))
C = G[0]
c_sym_ok = all(T(mul(C, G[a])) == mul(C, G[a]) for a in range(11))
def slash(p):                                # p = 11 contravariant components, p.q = -p0q0 + sum pi qi
    return addm(*[((-1 if a == 0 else 1)*p[a], G[a]) for a in range(11) if p[a]])
def dot(p, q): return -p[0]*q[0] + sum(p[a]*q[a] for a in range(1, 11))
spin3 = [mul(G[a], G[b]) for a, b in ((8, 9), (8, 10), (9, 10))]
spin3_preserves_C = all(iszero(addm((1, mul(T(M), C)), (1, mul(C, M)))) for M in spin3)
# random rational Lorentz transformation of the tangent 8-plane (indices 0..7) via Cayley transform
def lorentz8(seed):
    rng = random.Random(seed); n = 8
    S = mat(n, n)
    for i in range(n):
        for j in range(i + 1, n):
            v = Fr(rng.randint(-2, 2), rng.randint(1, 3)); S[i][j] = v; S[j][i] = -v
    etaM = mat(n, n, lambda i, j: (-1 if i == 0 else 1) if i == j else 0)
    A = mul(etaM, S)                          # A in so(1,7): A^T eta + eta A = 0
    IA = addm((1, mat(n, n, lambda i, j: int(i == j))), (1, A)); IAm = addm((1, mat(n, n, lambda i, j: int(i == j))), (-1, A))
    # invert IA by Gauss-Jordan
    aug = [r[:] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(IA)]
    for c in range(n):
        p = next(r for r in range(c, n) if aug[r][c] != 0); aug[c], aug[p] = aug[p], aug[c]
        pv = aug[c][c]; aug[c] = [x/pv for x in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]; aug[r] = [x - f*y for x, y in zip(aug[r], aug[c])]
    inv = [r[n:] for r in aug]
    Lm = mul(IAm, inv)
    assert mul(mul(T(Lm), etaM), Lm) == etaM
    return Lm
def embed(p3, Lm=None):                       # fixture signature (++-): components along e1, e2, e0
    v = [Fr(0)]*11; v[1], v[2], v[0] = Fr(p3[0]), Fr(p3[1]), Fr(p3[2])
    if Lm is not None:
        w = [sum(Lm[i][j]*v[j] for j in range(8)) for i in range(8)]; v = w + v[8:]
    return v
def check(quartet):
    P = quartet; S = [slash(p) for p in P]
    r = dict(null=all(dot(p, p) == 0 for p in P), conserved=all(sum(p[a] for p in P) == 0 for a in range(11)),
             pair_products_nonzero=sum(dot(P[i], P[j]) != 0 for i in range(4) for j in range(i + 1, 4)),
             pairing_symmetric=all(T(mul(C, s)) == mul(C, s) for s in S),
             one_leg_ranks=[rank(s) for s in S], pairing_ranks=[rank(mul(C, s)) for s in S],
             diagonal_rank=rank([row for s in S for row in s]),
             isotropic=iszero(addm(*[(1, mul(C, s)) for s in S])),
             spin3_commutes=all(iszero(addm((1, mul(M, s)), (-1, mul(s, M)))) for M in spin3 for s in S),
             tangent_directions_used=sum(any(p[a] != 0 for p in P) for a in range(8)))
    r['lagrangian'] = r['isotropic'] and r['diagonal_rank'] == 32 and r['pairing_ranks'] == [16]*4
    return r
fix = json.load(open(sys.argv[1]))['tests']
results = {}
for k, t in (enumerate(fix) if (sys.argv[3] if len(sys.argv) > 3 else 'all') in ('all', 'quartets') else []):
    results[f'fixture{k}'] = check([embed(p) for p in t['momenta']])
    results[f'fixture{k}_lorentz_rotated'] = check([embed(p, lorentz8(100 + k)) for p in t['momenta']])
if results: results['collinear_control'] = check([embed(p) for p in ([1, 0, 1], [1, 0, 1], [-1, 0, -1], [-1, 0, -1])])

# ---------- Chevalley/Fock: joint kernel of a Lagrangian in the spin module is a line ----------
def fock_check(n, seed, drop=0):
    for k in range(50):
        try: return _fock_check(n, seed*100 + k, drop)
        except StopIteration: continue
def _fock_check(n, seed, drop=0):
    rng = random.Random(seed); N = 2*n; D = 2**n
    def wedge(i):   # e_i acting by exterior multiplication on Lambda(R^n) (basis = bitmasks)
        M = mat(D, D)
        for s in range(D):
            if not s >> i & 1: M[s | 1 << i][s] = Fr((-1)**bin(s & ((1 << i) - 1)).count('1'))
        return M
    def contr(i):   # f_i by contraction; {e_i, f_j} = delta_ij for form x.y = sum (x_e y_f + x_f y_e)
        M = mat(D, D)
        for s in range(D):
            if s >> i & 1: M[s ^ 1 << i][s] = Fr((-1)**bin(s & ((1 << i) - 1)).count('1'))
        return M
    gens = [wedge(i) for i in range(n)] + [contr(i) for i in range(n)]
    J = mat(N, N, lambda i, j: int(abs(i - j) == n))           # Gram of the split form (e.f = 1)
    S = mat(N, N)
    for i in range(N):
        for j in range(i + 1, N):
            v = Fr(rng.randint(-2, 2), rng.randint(1, 2)); S[i][j] = v; S[j][i] = -v
    A = mul(J, S)                                                # A^T J + J A = 0
    Id = mat(N, N, lambda i, j: int(i == j))
    IA = addm((1, Id), (1, A)); aug = [r[:] + Id[i][:] for i, r in enumerate(IA)]
    for c in range(N):
        p = next(r for r in range(c, N) if aug[r][c] != 0); aug[c], aug[p] = aug[p], aug[c]
        pv = aug[c][c]; aug[c] = [x/pv for x in aug[c]]
        for r in range(N):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]; aug[r] = [x - f*y for x, y in zip(aug[r], aug[c])]
    g = mul(addm((1, Id), (-1, A)), [r[N:] for r in aug])
    assert mul(mul(T(g), J), g) == J
    # Lagrangian: images of e_1..e_n (columns 0..n-1); optionally drop some vectors (non-maximal isotropic)
    vecs = [[g[i][k] for i in range(N)] for k in range(n - drop)]
    ops = [addm(*[(v[i], gens[i]) for i in range(N) if v[i]]) for v in vecs]
    for v in vecs:
        for w in vecs: assert sum(v[i]*w[(i + n) % N] for i in range(N)) == 0
    stacked = [row for M in ops for row in M]
    return D - rank(stacked)
MODE = sys.argv[3] if len(sys.argv) > 3 else 'all'
fock = {f'n={n}': fock_check(n, n) for n in range(2, 7)} if MODE in ('all', 'fock') else None
fock_nonmax = {f'n={n},drop1': fock_check(n, 50 + n, drop=1) for n in range(2, 6)} if MODE in ('all', 'fock') else None
out = dict(gamma_words=W, clifford_relations=clifford_ok, C_gamma_symmetric=c_sym_ok, spin3_preserves_C=spin3_preserves_C,
           quartets=results, fock_joint_kernel_dims=fock, fock_nonmaximal_isotropic_dims=fock_nonmax,
           all_fixtures_lagrangian=all(v['lagrangian'] and v['spin3_commutes'] and v['null'] and v['conserved']
                                       for k, v in results.items() if k.startswith('fixture')) if results else None,
           collinear_control_fails=(not results['collinear_control']['lagrangian']) if results else None)
json.dump(out, open(sys.argv[2], 'w'), indent=1, default=str)
print(json.dumps({k: out[k] for k in out if k != 'quartets'}, default=str))
print({k: (v['one_leg_ranks'], v['diagonal_rank'], v['tangent_directions_used']) for k, v in results.items()})
