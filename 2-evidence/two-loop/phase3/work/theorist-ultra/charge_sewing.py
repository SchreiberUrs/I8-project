"""Exact linear relations of massless supercharges across bottom-flux cubic cuts."""
from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import combinations,permutations
from math import gcd,lcm
from pathlib import Path
import sys
import rs_null_flux as r

HERE=Path(__file__).resolve().parent
PIN="24324beac105d9ca7e092eed4959640cdfe3d04d0ffef23f3f34ebc21be17c34"


def primitive(vec):
    g=reduce(gcd,vec,0)
    if not g:
        return tuple(vec)
    if next(x for x in vec if x)<0:
        g=-g
    return tuple(x//g for x in vec)


def columns_basis(cols,kernel=False):
    cols=list(cols)
    size=len(cols[0]) if cols else 0
    piv={}
    deps=[]
    for j,values in enumerate(cols):
        row=tuple(values)+(tuple(int(i==j) for i in range(len(cols))) if kernel else ())
        for i,old in piv.items():
            if row[i]:
                a,b=old[i],row[i]
                row=primitive([a*x-b*y for x,y in zip(row,old)])
        lead=next((i for i in range(size) if row[i]),None)
        if lead is not None:
            piv[lead]=primitive(row)
        elif kernel:
            deps.append(primitive(row[size:]))
    return deps if kernel else list(piv.values())


def lin(cols,v):
    return tuple(sum(a*b for a,b in zip(v,slot) if a and b) for slot in zip(*cols))


def slashed(p,m):
    out=[0]*32
    for i,a in enumerate(p):
        if a:
            for n,v in r.blade((i,),m):
                out[n]+=a*v
    return out


def source_rows(h,axes):
    # On the physical quotient ker of any of the individual pairs is insufficient:
    # every contraction gamma(f_i) gamma(f_j) slash h must kill the parameter.
    cols=[]
    for m in range(32):
        z=slashed(h,m)
        row=[]
        for pair in combinations(axes,2):
            out=[0]*32
            for n,c in enumerate(z):
                if c:
                    for k,a in r.blade(pair,n):
                        out[k]+=a*c
            row+=out
        cols.append(tuple(row))
    return columns_basis(cols,True)


def vertex_relation(pl,pr,axes):
    h=[x-y for x,y in zip(pr,pl)]
    S=source_rows(h,axes)
    maps=[tuple(slashed(pl,m)+slashed(pr,m)) for m in range(32)]
    assert len(S)==24
    R=columns_basis(lin(maps,v) for v in S)
    assert len(R)==16
    return R


def join(L,R):
    # Elements are basis vectors in im(slash p_left) plus im(slash p_right).
    k=columns_basis([v[32:] for v in L]+[tuple(-x for x in v[:32]) for v in R],True)
    A=[v[:32]+(0,)*32 for v in L]+[(0,)*32+v[32:] for v in R]
    joined=columns_basis(lin(A,z) for z in k)
    assert len(joined)==16
    return joined,len(k)-len(joined)


def output_annihilators(R):
    return len(R)-len(columns_basis([v[32:] for v in R]))


def analyze(order,forms,point,t):
    nodes=[r.cut.scale(Q(1,sum(point)),z) for z in r.cut.routed(order,point)]
    dual=r.cut.smoothing([r.cut.basis[i] for i in order],nodes)
    data=[(*a,*(t*t*u for u in b),Q(t)) for a,b in zip(nodes,dual)]
    den=lcm(*(a.denominator for p in data for a in p))
    mom=[tuple(int(v*den) for v in p) for p in data]
    pieces=[vertex_relation(mom[i],mom[i+1],forms[f][1:]) for i,f in enumerate(order)]
    left=pieces[0]
    ds=[output_annihilators(left)]
    es=[]
    for right in pieces[1:]:
        left,e=join(left,right)
        es.append(e)
        ds.append(output_annihilators(left))
    return ds,es


def main():
    assert sha256((HERE/'rs_null_flux.py').read_bytes()).hexdigest()==PIN
    forms=r.forms_for((1,2,3,4,0))
    point=(1,2,3,4,5,6)
    for t in (0,1):
        ds,es=analyze(tuple(range(5)),forms,point,t)
        print("t",t,"annihilator dimensions",ds,"excesses",es,flush=True)
    if '--survey' in sys.argv:
        from collections import Counter
        counts=Counter()
        for order in permutations(range(5)):
            ds,es=analyze(order,forms,point,1)
            counts[(ds[-1],sum(es))]+=1
        print("order counts (final annihilator dimension, total excess)",counts)


if __name__=='__main__':
    main()
