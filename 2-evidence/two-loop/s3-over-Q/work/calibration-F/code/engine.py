"""calibration-F engine: honest graded Wick calculus + exact Berezin/Gaussian integration
for holomorphic-topological graphs on C x R (d = 1, r = 1).

Conventions (all stated, none taken from the package):
  * non-root vertex v has position (z_v, zb_v, t_v) and odd coordinates theta_v (= d zb_v), eta_v (= d t_v);
    the root sits at 0 with theta = eta = 0 (root block stripped; it is even for d odd).
  * edge e = (tail, head), Delta = x_tail - x_head, time T_e:
        u = Delta zb/(2T), w = Delta t/(2 sqrt T)
        Omega_e = C exp(-Delta z u - w^2) du ^ dw,  C = 1/(2 pi i sqrt(pi))
                = K_e + dT_e ^ p_e
        K_e = C E_e (d Dzb ^ d Dt) / (4 T^(3/2))
        p_e = C E_e (Dt d Dzb - 2 Dzb d Dt) / (8 T^(5/2))
    (K is normalized to the identity on a tree edge: Tr K = 1, see tree_edge_check()).
  * vertex trace: Berezin coefficient of theta_v eta_v (theta first), times the measure (2i dx dy) dt
    [= (d zb ^ d z) dt], i.e. the trace "int (du ^ dz) dw" of REPORT-pi0-integral.
  * Gaussian integration over the non-root vertices with holomorphic plane waves exp(k_v z_v):
        zb -> A^{-1} k,  <t t> = A^{-1},   A = B diag(1/(2T)) B^T
        factor (2 pi i)^(n-1)/det A  *  pi^((n-1)/2)/sqrt(det(A/2))
"""
import itertools
import sympy as sp

# ---------------------------------------------------------------- Grassmann algebra
def _merge_sign(a, b):
    """sign of sorting the concatenation a+b (both sorted tuples, disjoint)."""
    inv = 0
    j = 0
    for x in a:
        while j < len(b) and b[j] < x:
            j += 1
        inv += j
    # inversions = number of pairs (x in a, y in b) with y < x
    return -1 if inv % 2 else 1

class GA:
    __slots__ = ("t",)
    def __init__(self, terms=None):
        self.t = terms if terms is not None else {}
    @staticmethod
    def gen(i):
        return GA({(i,): sp.Integer(1)})
    @staticmethod
    def scal(c):
        return GA({(): sp.sympify(c)})
    def __add__(self, o):
        r = dict(self.t)
        for k, c in o.t.items():
            r[k] = r.get(k, 0) + c
        return GA({k: c for k, c in r.items() if c != 0})
    def __neg__(self):
        return GA({k: -c for k, c in self.t.items()})
    def __sub__(self, o):
        return self + (-o)
    def scale(self, c):
        c = sp.sympify(c)
        return GA({k: sp.expand(c * v) for k, v in self.t.items() if v != 0})
    def __mul__(self, o):
        r = {}
        for a, ca in self.t.items():
            sa = set(a)
            for b, cb in o.t.items():
                if sa.intersection(b):
                    continue
                s = _merge_sign(a, b)
                k = tuple(sorted(a + b))
                r[k] = r.get(k, 0) + s * ca * cb
        return GA({k: sp.expand(c) for k, c in r.items() if sp.expand(c) != 0})
    def coeff(self, mono):
        return self.t.get(tuple(sorted(mono)), sp.Integer(0))

# ---------------------------------------------------------------- graph data
class Graph:
    """vertices 0..n-1 (root = 0); edges: list of (tail, head) in REFERENCE order."""
    def __init__(self, n, edges, kext):
        self.n = n
        self.edges = edges
        self.E = len(edges)
        self.kext = kext                      # dict vertex -> holomorphic momentum symbol (non-root only matter)
        self.zb = [None] + [sp.Symbol(f"zb{v}") for v in range(1, n)]
        self.tt = [None] + [sp.Symbol(f"t{v}") for v in range(1, n)]
        self.T = [sp.Symbol(f"T{e+1}", positive=True) for e in range(self.E)]
    # odd generators: theta_v -> 2(v-1), eta_v -> 2(v-1)+1
    def theta(self, v):
        return GA() if v == 0 else GA.gen(2 * (v - 1))
    def eta(self, v):
        return GA() if v == 0 else GA.gen(2 * (v - 1) + 1)
    def pos(self, arr, v):
        return sp.Integer(0) if v == 0 else arr[v]
    def Kform(self, e):
        a, b = self.edges[e]
        return (self.theta(a) - self.theta(b)) * (self.eta(a) - self.eta(b))
    def pform(self, e):
        a, b = self.edges[e]
        dzb = self.theta(a) - self.theta(b)
        dt = self.eta(a) - self.eta(b)
        Dzb = self.pos(self.zb, a) - self.pos(self.zb, b)
        Dt = self.pos(self.tt, a) - self.pos(self.tt, b)
        return dzb.scale(Dt) - dt.scale(2 * Dzb)
    def top(self):
        return tuple(range(2 * (self.n - 1)))
    def laplacian(self):
        n = self.n
        A = sp.zeros(n - 1, n - 1)
        for e, (a, b) in enumerate(self.edges):
            g = 1 / (2 * self.T[e])
            for v in (a, b):
                if v:
                    A[v - 1, v - 1] += g
            if a and b:
                A[a - 1, b - 1] -= g
                A[b - 1, a - 1] -= g
        return A
    def Q_poly(self, m, order=None):
        """Berezin integral of the ordered product (order = list of edges, default reference order)
        with K on edge m and p on the others: a polynomial in zb_v, t_v with integer coefficients."""
        order = list(range(self.E)) if order is None else order
        prod = GA.scal(1)
        for e in order:
            prod = prod * (self.Kform(e) if e == m else self.pform(e))
        return prod.coeff(self.top())
    def gauss(self, Q, Tvals=None):
        """<Q(zb -> A^-1 k, t)> with <t t> = A^-1.  Tvals: optional dict of rational values for the T symbols."""
        A = self.laplacian()
        if Tvals is not None:
            A = A.subs(Tvals)
        Cm = A.inv()
        kv = sp.Matrix([self.kext.get(v, 0) for v in range(1, self.n)])
        zeta = Cm * kv
        Q = sp.expand(Q.subs({self.zb[v]: zeta[v - 1] for v in range(1, self.n)}, simultaneous=True))
        ts = [self.tt[v] for v in range(1, self.n)]
        # Wick: exp( (1/2) sum C_ij d_i d_j ) Q at t = 0 ; degree <= 4 in t here, loop until exhausted
        total = sp.Integer(0)
        cur = Q
        fact = 1
        kk = 0
        while cur != 0:
            total += cur.subs({t: 0 for t in ts}) / fact
            nxt = sp.Integer(0)
            for i in range(len(ts)):
                for j in range(len(ts)):
                    nxt += Cm[i, j] * sp.diff(cur, ts[i], ts[j]) / 2
            cur = sp.expand(nxt)
            kk += 1
            fact *= kk
            if kk > 6:
                raise RuntimeError("Wick did not terminate")
        return sp.simplify(total), A.det()

# ---------------------------------------------------------------- Wick signs
def honest_sign(word, edge_slots, m, order=None):
    """word: list of (name, parity) in vertex order then slot order.
    edge_slots[e] = (G-slot name, M-slot name).  Contract all edges except m with the (odd-form) kernel p,
    in the given order, each time graded-commuting the pair to the FRONT and replacing it by a kernel token;
    contract edge m last with the (even-form) kernel K, placed at the front (Delta is the outermost operator).
    Returns (sign, remaining external word) where sign includes the reordering of the kernel tokens into
    reference order (K in slot m)."""
    E = len(edge_slots)
    w = list(word)
    sign = 1
    order = [e for e in range(E) if e != m] if order is None else order
    for e in order + [m]:
        g, mm = edge_slots[e]
        for name in (mm, g):                  # move M to front, then G to front: front pair [G M]
            j = [x[0] for x in w].index(name)
            par = w[j][1]
            before = sum(x[1] for x in w[:j])
            if (par * before) % 2:
                sign = -sign
            w.pop(j)
        w.insert(0, (("ker", e), 0 if e == m else 1))
    kers = [x for x in w if isinstance(x[0], tuple) and x[0][0] == "ker"]
    rest = [x for x in w if not (isinstance(x[0], tuple) and x[0][0] == "ker")]
    assert w[:len(kers)] == kers
    # reorder kernel tokens into increasing edge order; only odd tokens (p) matter
    seq = [x[0][1] for x in kers if x[1] == 1]
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    if inv % 2:
        sign = -sign
    return sign, rest

def package_sigma(word, edge_slots):
    """SIGNS-theta rule: read the odd slots in vertex order then slot order, replace each internal odd slot by its
    reference edge number (1-based), external odd slots by E+1, E+2, ... in order of appearance; parity."""
    E = len(edge_slots)
    mslot_edge = {mm: e + 1 for e, (g, mm) in enumerate(edge_slots)}
    seq = []
    nxt = E + 1
    for name, par in word:
        if par == 1:
            if name in mslot_edge:
                seq.append(mslot_edge[name])
            else:
                seq.append(nxt)
                nxt += 1
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    return -1 if inv % 2 else 1
