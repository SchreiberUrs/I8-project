"""Own exterior algebra on 11 axes: forms as {mask: coeff} in the basis dx^{a1}..dx^{ap}, a1<..<ap (lowered)."""
from fractions import Fraction as F
from fr_common import dual, perm_sign
def ids(m): return [i for i in range(11) if m >> i & 1]
def wsign(a, b):
    """sign of dx^A ^ dx^B -> dx^{A|B} (increasing)."""
    s = 0
    for i in ids(a):
        s += bin(b & ((1 << i) - 1)).count('1')
    return -1 if s % 2 else 1
def wedge(*forms):
    out = {0: F(1)}
    for f in forms:
        new = {}
        for a, x in out.items():
            for b, y in f.items():
                if a & b: continue
                k = a | b; new[k] = new.get(k, 0) + wsign(a, b) * x * y
        out = {k: v for k, v in new.items() if v}
    return out
def lower_form(raised):
    """raised components C^{a<b<c} (insertion_map masks) -> lowered form coefficients C_{a'<b'<c'}."""
    out = {}
    for m, v in raised.items():
        I = ids(m); D = [dual(i) for i in I]
        # C_{D} with D in the order of I: reorder to increasing
        out[sum(1 << d for d in D)] = out.get(sum(1 << d for d in D), 0) + perm_sign(D) * F(v)
    return {k: v for k, v in out.items() if v}
def covector(p_raised):
    return {1 << dual(a): F(v) for a, v in p_raised.items() if v}
def raise_form(lowered): return lower_form(lowered)   # eta is an involution on axes
def top(form):
    return form.get((1 << 11) - 1, F(0))
def inner(f1, f2):
    """sum over a1<..<ap of f1_{A} f2^{A} with f2 raised from lowered."""
    r = raise_form(f2)
    return sum(v * r.get(m, 0) for m, v in f1.items())
