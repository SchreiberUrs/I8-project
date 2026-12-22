"""A direct three-factor primitive scalar row for the (3,2,1,0) read.
Use the single missing low vacuum first. In the remaining tensor, all
joint invariants have four holes. Work in the real Euclidean octonion
spin frame, using exact integer exterior matrices throughout.
"""
from A0010_trace import side
from A0010_fiveplane import basis
from physical_gravitino_cut import fmpz_mat
from collections import defaultdict
from itertools import combinations,product
from math import gcd
from functools import reduce
import numpy as np,json
def add(a,k,v):
    if v:a[k]=a.get(k,0)+v
    if k in a and not a[k]:del a[k]
def scale(a,c):return {k:v*c for k,v in a.items() if v*c}
def plus(*xs):
    a={}
    for x in xs:
        for k,v in x.items():add(a,k,v)
    return a
def wedge(a,b,limit=None):
    d={}
    for x,s in a.items():
        for y,t in b.items():
            if x&y:continue
            k=x|y
            if limit and any(((k>>(8*i))&255).bit_count()>n for i,n in enumerate(limit)):continue
            add(d,k,s*t*side(x,y))
    return d
def star(a):return {255^k:v*side(k,255^k) for k,v in a.items()}
def masks(n):return sorted(sum(1<<i for i in I) for I in combinations(range(8),n))
def geometry():
    # Recover each octonionic two-form from the already verified wedge maps.
    M,B=basis();om=[]
    for A in B:
        f={}
        for m in masks(2):
            k=next(j for j in range(8) if not m>>j&1)
            add(f,m,int(A[M.index(m|1<<k),k])*side(m,1<<k))
        om.append(f)
    phi=plus(*(wedge(v,v) for v in om))
    g=reduce(gcd,map(abs,phi.values()));phi={m:c//g for m,c in phi.items()}
    assert len(phi)==14 and set(map(abs,phi.values()))=={1}
    return om,phi
def symbolic(phi):
    u=[{1<<i:1,1<<(16+i):-1} for i in range(8)]
    v=[{1<<(8+i):1,1<<(16+i):-1} for i in range(8)]
    us=[{} for i in range(5)]
    for m,c in phi.items():
        I=[j for j in range(8) if m>>j&1]
        for T in product((0,1),repeat=4):
            a={0:c}
            for j,z in zip(I,T):a=wedge(a,(v,u)[z][j])
            us[sum(T)]=plus(us[sum(T)],a)
    f=plus(*(wedge(x,y) for x,y in zip(u,v)))
    return us+[wedge(f,f)]
def split(k):return [k&255,(k>>8)&255,k>>16]
def physical(x,qs,limits=(2,4,6)):
    bad=[]
    for k,v in x.items():
        m=split(k)
        if any(int(s).bit_count()>d for s,d in zip(m,limits)):bad.append(('over',k,v))
    out={}
    for _,k,v in bad:out[(-1,k)]=v
    for i,(n,forms) in enumerate(zip(limits,qs)):
        for a,f in enumerate(forms):
            for k,c in x.items():
                m=(k>>(8*i))&255;v=f.get(m,0)
                if v:add(out,(i,a,k^(m<<(8*i))),c*v)
    return out
def cnull(rows):
    a=fmpz_mat(rows);n,k=a.nullspace()
    return [[int(n[i,j])//reduce(gcd,[abs(int(n[q,j])) for q in range(n.nrows())]) for i in range(n.nrows())] for j in range(k)]
def array_rows(xs,ms):return [[f.get(m,0) for m in ms] for f in xs]
def bottom_cov(x):
    for i in range(8):x=wedge({1<<(8*j+i):1 for j in range(3)},x,(2,4,6))
    out=np.zeros((28,70,28),dtype=np.int64);ms=[masks(k) for k in (2,4,6)];inds=[{m:i for i,m in enumerate(mm)} for mm in ms]
    for k,v in x.items():
        t=tuple(a[m] for a,m in zip(inds,split(k)));out[t]=v
    return out
def main():
    om,phi=geometry();qs=[om,[star(wedge(a,b)) for i,a in enumerate(om) for b in om[i:]],list(map(star,om))]
    xs=symbolic(phi);bad=[physical(x,qs) for x in xs];keys=sorted(set.union(*(set(v) for v in bad)))
    ker=cnull([[b.get(k,0) for b in bad] for k in keys]);assert len(ker)==2,ker
    cycles=[plus(*(scale(x,d) for x,d in zip(xs,q))) for q in ker]
    assert all(not physical(x,qs) for x in cycles)
    Ps=[np.array(cnull(array_rows(ff,masks(n))),dtype=np.int64) for n,ff in zip((2,4,6),qs)]
    C=[]
    for x in cycles:
        a=bottom_cov(x)
        for p in Ps:a=np.moveaxis(np.tensordot(p,a,axes=(1,0)),0,-1)
        C.append(a)
    assert C[0].shape==(21,42,21)
    rr=np.column_stack([a.ravel() for a in C]);rows=np.unique(rr,axis=0);co=cnull(rows.tolist());assert len(co)==1
    dual=plus(*(scale(x,c) for x,c in zip(cycles,co[0])))
    gram=[[sum(v*y.get(k,0) for k,v in x.items()) for y in cycles] for x in cycles]
    vals=[sum(v*x.get(k,0) for k,v in dual.items()) for x in cycles]
    q33=[om,om,[]];errors=[physical(x,q33,(2,2,7)) for x in xs]
    keys33=sorted(set.union(*(set(z) for z in errors)))
    ker33=cnull([[b.get(k,0) for b in errors] for k in keys33]);assert ker33==[ker[1]] or ker33==[[-v for v in ker[1]]],ker33
    assert any(vals) and not any(sum(c*a for c,a in zip(co[0],e)) for e in rows)
    return dict(four_hole_generators=['C(v^4)','C(uv^3)','C(u^2v^2)','C(u^3v)','C(u^4)','B(u,v)^2'],
                closed_physical=ker,closed_3300=ker33,closed_gram=gram,dual_linear_combination=co[0],dual_values=vals,
                dual_sparse_terms=len(dual),bottom_tensor_dimensions=[21,42,21],incoming_distinct_projected_rows=rows.tolist(),
                coefficients_in_hole_basis={str(k):v for k,v in sorted(dual.items())})
if __name__=='__main__':print(json.dumps(main(),indent=2))
