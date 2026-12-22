"""Physical five-cubic cut with all five bottom external multiplets left open."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path

import charge_sewing as c

HERE = Path(__file__).resolve().parent
PIN = "87abd480dfbbdaf0f0ae10176cb301e41aa86696b4c3cf5bde18d22bf8f8e045"


def geometry(order, point, t):
    nodes = [c.r.cut.scale(Fraction(1, sum(point)), z)
             for z in c.r.cut.routed(order, point)]
    recoil = c.r.cut.smoothing([c.r.cut.basis[i] for i in order], nodes)
    vecs = [(*p, *(t*t*x for x in w), Fraction(t)) for p,w in zip(nodes,recoil)]
    den = lcm(*(x.denominator for p in vecs for x in p))
    return [tuple(int(den*x) for x in p) for p in vecs]


def slash_columns(p):
    return [tuple(c.slashed(p, m)) for m in range(32)]


def leaf(left, right, index):
    h = tuple(y-x for x,y in zip(left,right))
    assert [j for j in range(5) if h[j]] == [index]
    null = c.columns_basis(slash_columns(h), True)
    end = [a+b for a,b in zip(slash_columns(left),slash_columns(right))]
    two = [2**i+2**j for i,j in combinations(range(5),2) if index not in (i,j)]
    pairs = [(c.lin(end,v), (0,)*6) for v in null]
    for m in range(32):
        if m.bit_count() <= 2:
            pairs.append((end[m], tuple(int(m==u) for u in two)))
    rows = c.columns_basis(e[:32]+z+e[32:] for e,z in pairs)
    assert len(rows) == 19
    return rows


def sew(left, right):
    match = c.columns_basis([v[-32:] for v in left] +
                            [tuple(-x for x in v[:32]) for v in right], True)
    outer = [v[:-32]+(0,)*(len(right[0])-32) for v in left] + [
        (0,)*(len(left[0])-32)+v[32:] for v in right]
    result = c.columns_basis(c.lin(outer,k) for k in match)
    assert len(result) == len(left)+len(right)-16
    return result, len(match)-len(result)


def ranks(rows):
    # Schmidt rank across the bottom-leaves/outer-pair bipartition.
    leaves = [v[32:-32] for v in rows]
    ends = [v[:32]+v[-32:] for v in rows]
    k = len(leaves[0])
    d = len(rows)-len(c.columns_basis(ends))
    e = len(rows)-len(c.columns_basis(leaves))
    assert k//2-d == 16-e
    return d,e,2**(k//2-d)


def analyze(order, point, t):
    mom = geometry(order, point, t)
    pieces = [leaf(mom[j],mom[j+1],i) for j,i in enumerate(order)]
    tensor = pieces[0]
    entries = [(len(tensor), 0, ranks(tensor))]
    for part in pieces[1:]:
        tensor, excess = sew(tensor,part)
        entries.append((len(tensor), excess, ranks(tensor)))
    return entries, tensor


if __name__ == "__main__":
    assert sha256((HERE/"charge_sewing.py").read_bytes()).hexdigest() == PIN
    for point in ((1,2,3,4,5,6),(1,1,1,1,1,1),(3,1,4,1,5,9)):
        for t in (0,1):
            s,_ = analyze(tuple(range(5)),point,t)
            print(point,t,s,flush=True)

