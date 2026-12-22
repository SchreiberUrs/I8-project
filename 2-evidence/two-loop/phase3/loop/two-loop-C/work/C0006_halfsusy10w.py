"""C6.2(c10) (track C): the same computation for 10D SYM (control), chiral coordinates of A's frame.
C6.2(c) (track C): 11D.  Cohomology of the q-vacuum, theta_k-independent sector of a massless plane wave.

Null k with k_0 = k_5 = 1 (A's frame, metric S = diag(+,+,+,+,+,-,-,-,-,-,+)).  K = C(G^0 + G^5) is a signed pairing
of the odd coordinates i <-> 32 - i (values +-2) and vanishes on the even coordinates, so
    ker K = span{e_even} (theta_k: 16 even theta's),   e_j = coordinate i_j in {1,3,...,15},  f_j = 32 - i_j.
q-vacuum (q_{e_j} F = 0):  F = exp(-1/2 sum theta^j thetat^j) G(thetat^0..7),  and Q = lambda D acts on G as
    d = sum_j ( - lambda_{i_j} thetat^j  +  K_{i_j, 32-i_j} lambda_{32-i_j} d/dthetat^j ).
Coefficients: polynomials in all 32 lambda's modulo the 11 pure-spinor quadrics (lambda C G^a lambda) (taken in the
weight-homogeneous combinations a +- (a+5) and 10).  Grading: Z^5 weights of the Fock frame (diag of G^j G^{j+5}),
thetat^j weight (w(32-i_j) - w(i_j))/2; d is homogeneous.
H^n (ghost number n = polynomial degree) of this sector, per weight block, exactly mod P:
    H^n_w = nullity([d_n | I_{n+1}]) - nullity(I_{n+1}) - rank([d_{n-1} | I_n]).
Expected for 11D supergravity: H^0 = H^1 = H^2 = 0 and H^3 = 1; then the 256 physical states are c^S |Omega_q> (x) phi
and every on-shell plane-wave external has a strictly SUSY-covariant (Gaussian) representative.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
from collections import defaultdict
import numpy as np
import C0002_kernels as K0
from flint import nmod_mat

P = int(_os.environ.get('C6_PRIME', '1048573'))
SUF = '' if P == 1048573 else '-p%d' % P
G = [g.astype(np.int64) for g in K0.G]
C = K0.C.astype(np.int64)
W = np.array([np.diag(G[j].dot(G[j + 5])) for j in range(5)]).T          # (32, 5) weights +-1
Km = C.dot(G[0]) + C.dot(G[5])
VP = [i for i in range(32) if np.diag(G[10])[i] == 1]
EI = [3, 5, 9, 15]
FI = [32 - i for i in EI]
KAP = [int(Km[i, 32 - i]) for i in EI]
NT = 4
TW = [tuple(((W[f] - W[e]) // 2).tolist()) for e, f in zip(EI, FI)]      # thetat weights
DW = tuple(((W[EI[0]] + W[FI[0]]) // 2).tolist())                       # weight of d
for e, f in zip(EI, FI):
    assert tuple(((W[e] + W[f]) // 2).tolist()) == DW
    assert Km[e, f] != 0 and Km[e, e] == 0

# quadrics as dicts over degree-2 monomials (sorted index pairs), weight-homogeneous combinations
def quad(a):
    M = C.dot(G[a])
    out = defaultdict(int)
    for x in range(32):
        for y in range(32):
            if M[x, y]:
                out[tuple(sorted((x, y)))] += int(M[x, y])
    return {m: c % P for m, c in out.items() if c % P}


def addq(q1, q2, s):
    out = defaultdict(int)
    for m, c in q1.items():
        out[m] += c
    for m, c in q2.items():
        out[m] += s * c
    return {m: c % P for m, c in out.items() if c % P}


QUADS = []
for a in range(5):
    qa, qb = quad(a), quad(a + 5)
    QUADS += [addq(qa, qb, 1), addq(qa, qb, -1)]
QUADS = [{m: c for m, c in q.items() if m[0] in VP and m[1] in VP} for q in QUADS]
QUADS = [q for q in QUADS if q]


def mweight(m):
    w = np.zeros(5, dtype=np.int64)
    for x in m:
        w += W[x]
    return tuple(w.tolist())


def qweight(q):
    ws = {mweight(m) for m in q}
    assert len(ws) == 1, ws
    return ws.pop()


QW = [qweight(q) for q in QUADS]


def sweight(S):
    w = np.zeros(5, dtype=np.int64)
    for j in S:
        w += np.array(TW[j])
    return tuple(w.tolist())


SUBS = [S for r in range(NT + 1) for S in itertools.combinations(range(NT), r)]
SW = {S: sweight(S) for S in SUBS}

_MON = {}


def monos(n):
    if n not in _MON:
        byw = defaultdict(list)
        for m in itertools.combinations_with_replacement(VP, n):
            byw[mweight(m)].append(m)
        _MON[n] = byw
    return _MON[n]


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def basis(n, w):
    """ambient basis of weight w at degree n: list of (S, monomial)."""
    out = []
    M = monos(n)
    for S in SUBS:
        out.extend((S, m) for m in M.get(sub(w, SW[S]), []))
    return out


def ideal_gens(n, w):
    """generators (S, quad index, monomial of degree n-2) of Lambda (x) I_n with weight w, as dict vectors."""
    if n < 2:
        return []
    out = []
    M = monos(n - 2)
    for S in SUBS:
        for qi, q in enumerate(QUADS):
            for m in M.get(sub(sub(w, SW[S]), QW[qi]), []):
                vec = defaultdict(int)
                for m2, c in q.items():
                    vec[(S, tuple(sorted(m + m2)))] += c
                out.append({k: v % P for k, v in vec.items() if v % P})
    return out


def d_apply(S, m):
    res = defaultdict(int)
    for j in range(NT):
        if j not in S:
            S2 = tuple(sorted(S + (j,)))
            sign = (-1) ** sum(1 for t in S if t < j)
            res[(S2, tuple(sorted(m + (EI[j],))))] -= sign
        else:
            pos = S.index(j)
            S2 = tuple(t for t in S if t != j)
            res[(S2, tuple(sorted(m + (FI[j],))))] += (-1) ** pos * KAP[j]
    return {k: v % P for k, v in res.items() if v % P}


def rank_of_columns(cols, rowidx):
    """rank of the matrix whose columns are the given dict vectors (keys in rowidx)."""
    if not cols:
        return 0
    nr = len(rowidx)
    # build as rows = columns (rank of transpose)
    rows = []
    for c in cols:
        r = [0] * nr
        for k, v in c.items():
            r[rowidx[k]] = v
        rows.append(r)
    return nmod_mat(rows, P).rank()


def H(n, w):
    """H^n in weight block w (weight of the degree-n source)."""
    w1 = add(w, DW)
    Y = basis(n + 1, w1)
    yidx = {b: i for i, b in enumerate(Y)}
    X = basis(n, w)
    dcols = [d_apply(S, m) for (S, m) in X]
    I1 = ideal_gens(n + 1, w1)
    r_dI = rank_of_columns(dcols + I1, yidx)
    r_I1 = rank_of_columns(I1, yidx)
    null_dI = len(dcols) + len(I1) - r_dI
    null_I1 = len(I1) - r_I1
    ker = null_dI - null_I1                     # dim {x in X : d x in I_{n+1}}  (includes Lambda x I_n)
    # subtract I_n and the image of d_{n-1} (mod I_n): rank([d_{n-1} | I_n]) in X
    xidx = {b: i for i, b in enumerate(X)}
    In = ideal_gens(n, w)
    if n >= 1:
        w0 = sub(w, DW)
        Xm = basis(n - 1, w0)
        dprev = [d_apply(S, m) for (S, m) in Xm]
    else:
        dprev = []
    r_prev = rank_of_columns(dprev + In, xidx)
    return ker - r_prev, dict(X=len(X), Y=len(Y), I_next=len(I1), I_n=len(In))


def all_weights(n):
    ws = set()
    M = monos(n)
    for S in SUBS:
        for mw in M:
            ws.add(add(mw, SW[S]))
    return sorted(ws)


if __name__ == '__main__':
    t0 = time.time()
    n = int(sys.argv[1])
    only = sys.argv[2] if len(sys.argv) > 2 else None
    res, tot = {}, 0
    wl = all_weights(n)
    if only == 'sym':      # weights invariant under permutations of modes 1,2,3
        wl = [w for w in wl if w[1] == w[2] == w[3]]
    print('degree', n, 'blocks', len(wl), flush=True)
    for w in wl:
        h, dims = H(n, w)
        if h:
            res[str(w)] = dict(H=h, **dims)
            print('  block', w, 'H =', h, dims, round(time.time() - t0, 1), flush=True)
        tot += h
    print('degree', n, 'total H =', tot, 'blocks', len(wl), round(time.time() - t0, 1), flush=True)
    json.dump(dict(prime=P, degree=n, subset=only, total=tot, nonzero_blocks=res, blocks=len(wl),
                   seconds=round(time.time() - t0, 1)),
              open('C0006-halfsusy10w-n%d%s%s.json' % (n, '-' + only if only else '', SUF), 'w'), indent=1)
