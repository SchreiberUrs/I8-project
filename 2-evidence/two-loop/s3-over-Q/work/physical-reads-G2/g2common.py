"""G2 own primitives: exterior algebra on 11 axes, Witt metric, 5d Clifford module.
Axes 0-4 = e1..e5 (antiholomorphic tangents, holomorphic momentum h lives here),
5-9 = f1..f5, 10 = t.  Witt metric: eta(e_i,f_i)=1, eta(t,t)=1.
Written independently of A2-clifford-lab.py; only conventions are taken from GATE-A2 §5."""
import sys
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
PI0 = Path(__file__).resolve().parent.parent/'twisted'/'pi0'
sys.path.insert(0, str(PI0))

N = 11
def dual(a):            # metric partner of an axis
    return a+5 if a < 5 else (a-5 if a < 10 else 10)

def perm_sign(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        for j in range(i+1, len(seq)):
            if seq[i] > seq[j]: s = -s
            elif seq[i] == seq[j]: return 0
    return s

def bits(m): return [i for i in range(N) if m >> i & 1]

def wedge_mask(m1, m2):
    """sign of e_{m1} ^ e_{m2} relative to e_{m1|m2} (0 if overlap)."""
    if m1 & m2: return 0
    s = 1
    for i in bits(m1):
        # count bits of m2 below i -> each must pass i
        s *= (-1) ** bin(m2 & ((1 << i) - 1)).count('1')
    return s

def wedge(A, B):
    out = {}
    for m1, a in A.items():
        for m2, b in B.items():
            s = wedge_mask(m1, m2)
            if s:
                out[m1 | m2] = out.get(m1 | m2, 0) + s*a*b
    return {k: v for k, v in out.items() if v}

def vec(d):             # vector dict axis->coef  to 1-form-like dict mask->coef
    return {1 << a: v for a, v in d.items() if v}

def lower_multivector(A):
    """eta-flat: replace each raised axis a by the covector index dual(a), keep the
    order of factors, then sort.  Result: coefficients on dx^{i1}^...^dx^{ik}."""
    out = {}
    for m, v in A.items():
        idx = [dual(a) for a in bits(m)]
        s = perm_sign(idx)
        mm = sum(1 << i for i in idx)
        out[mm] = out.get(mm, 0) + s*v
    return {k: v for k, v in out.items() if v}

TOP = (1 << N) - 1
def dot(p, q):          # eta(p,q) for raised vectors p,q (axis->coef)
    return sum(v*q.get(dual(a), 0) for a, v in p.items())

# ---------- 5d spinors: Lambda^* L^*, basis monomials = 5-bit masks ----------
def iota(i, s):          # contraction with e_i on spinor dict
    out = {}
    for m, v in s.items():
        if m >> i & 1:
            sg = (-1) ** bin(m & ((1 << i) - 1)).count('1')
            out[m ^ (1 << i)] = out.get(m ^ (1 << i), 0) + sg*v
    return out

def ext(i, s):           # e^i ^ (.)
    out = {}
    for m, v in s.items():
        if not m >> i & 1:
            sg = (-1) ** bin(m & ((1 << i) - 1)).count('1')
            out[m | (1 << i)] = out.get(m | (1 << i), 0) + sg*v
    return out

def gam(a, s):           # gamma(axis a): e_i -> 2 iota_i, f_i -> e^i ^, t -> (-1)^deg
    if a < 5: return {m: 2*v for m, v in iota(a, s).items()}
    if a < 10: return ext(a-5, s)
    return {m: (-1) ** bin(m).count('1') * v for m, v in s.items()}

def gam_vec(p, s):        # gamma(p) for raised vector p
    out = {}
    for a, c in p.items():
        for m, v in gam(a, s).items(): out[m] = out.get(m, 0) + c*v
    return {k: v for k, v in out.items() if v}

def Bpair(s, t):          # B(s,t) = [(-1)^{k(k+1)/2} s^t]_Omega, s homogeneous pieces
    tot = 0
    for m1, a in s.items():
        k = bin(m1).count('1')
        for m2, b in t.items():
            if m1 | m2 == 31 and not m1 & m2:
                # sign of e^{m1} ^ e^{m2} in e^{12345}
                sg = 1
                for i in range(5):
                    if m1 >> i & 1: sg *= (-1) ** bin(m2 & ((1 << i) - 1)).count('1')
                tot += (-1) ** (k*(k+1)//2) * sg * a * b
    return tot

def gamma_antisym(axes_list, s):
    """Gamma_{[a1...an]} acting on s, axes are lower-index labels; Gamma_a = gam(a)."""
    out = {}
    n = len(axes_list)
    from math import factorial
    for perm in permutations(range(n)):
        sg = perm_sign(perm)
        r = dict(s)
        for idx in reversed(perm):
            r = gam(axes_list[idx], r)
        for m, v in r.items(): out[m] = out.get(m, 0) + F(sg, factorial(n))*v
    return {k: v for k, v in out.items() if v}
