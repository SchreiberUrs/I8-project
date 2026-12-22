"""Subsubleading soft-graviton part of the 3330 ordinary-tree detector.
Low leg is the innermost expansion. Holomorphic spinors on that leg are
(tau*b,r); at each negative high leg take (k_j,t_j*r_j), so after the low
coefficient the required high coefficient is the constant in each t_j.
"""
from fractions import Fraction as F
from itertools import combinations
from math import prod,comb
from pathlib import Path
import json,sys
from contextlib import redirect_stdout
from io import StringIO
from A0006_benchmark import controls
def br(a,b):return a[0]*b[1]-a[1]*b[0]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(s,a):return tuple(s*x for x in a)
def conv(a,b):return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k) for k in range(3)]
def plus(a,b):return [x+y for x,y in zip(a,b)]
def power(a,n):
    r=[1,0,0]
    for _ in range(n):r=conv(r,a)
    return r
def inv(a):
    x=F(1,a[0]);return [x,-a[1]*x*x,a[1]**2*x**3-a[2]*x*x]
def linbr(u,v):return [br(u[0],v[0]),br(u[0],v[1])+br(u[1],v[0]),br(u[1],v[1])]
def moments(ls,ts,b,r,bases,pattern=(0,1)):
    # Plus-helicity emission, same reference hard leg in both slots. Expand
    # only through tau^2, cancelling the explicit <ref,i> denominators first.
    ref=2;zero=(0,0);one=[1,0,0];a=br(ls[ref][0],b);B=br(ts[0],ts[1])
    factors=[0,0,0]
    assert not any(ls[ref][1]) and a
    for i in range(6):
        if i==ref:continue
        e=linbr(ls[ref],ls[i]);den=linbr((b,zero),ls[i]);u=br(r,ts[i]);assert den[0]
        delta=br(r,ts[1]) if i==0 else br(ts[0],r) if i==1 else 0
        q=[0,0,0]
        for n in range(3):
            v=power(e,2-n)
            for j in range(3-n):q[j+n]+=comb(8,n)*B**(8-n)*a**n*delta**n*v[j]
        fac=conv(q,inv(den));factors=plus(factors,[F(u)*z/a**2 for z in fac])
    ed={(i,j):linbr(ls[i],ls[j]) for i,j in combinations(range(6),2)}
    def word(pairs,n):
        w=one
        for i,j in pairs:w=conv(w,power(ed[min(i,j),max(i,j)],n))
        return w
    f=[[0,0,0],[0,0,0]]
    for P in bases:f[0]=plus(f[0],word(P,4))
    for i,j in combinations(range(1,6),2):
        t=(0,i,j);u=tuple(k for k in range(6) if k not in t)
        f[1]=plus(f[1],word(list(combinations(t,2))+list(combinations(u,2)),2))
    return [conv(v,factors)[2] for v in f]
def main():
    controls();arc=Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
    sys.path.insert(0,str(arc))
    with redirect_stdout(StringIO()):import seven_mhv_global as M
    a=(1,0);bh=[(1,0),(0,1),(-1,-1)];zero=(0,0)
    cases=[]
    for b,r in [((4,1),(1,2)),((-2,3),(3,-2)),((1,2),(-1,3)),((0,1),(2,2))]:
        ks=[(2,1),(-2,3),(4,-1)]
        # Generic high directions must avoid the low-angle pole during
        # extraction; only afterwards need the common opposite-ray values.
        if any(not br(b,k) for k in ks):ks=[(2,1),(1,1),(4,-1)]
        ls=[(a,scale(-r[i],b)) for i in (0,1)]+[(a,zero)]+[(k,zero) for k in ks]
        got=moments(ls,bh+[zero]*3,b,r,M.match(tuple(range(6))))
        target=F(126*prod(br(a,k)**4 for k in ks)*prod(br(r,x) for x in bh),br(a,b))
        assert got==[target,0],(got,target)
        cases.append(dict(b=b,r=r,match=str(got[0]),triangles=str(got[1])))
    fits=json.loads((Path(__file__).parent/'A0010-graviton-lower.json').read_bytes())['fits']
    raw=[str(126*F(z[0])) for z in fits];assert raw==['0','0','-1512']+['0']*6
    return dict(unit_matching=126,unit_triangles=0,reference_and_eight_lower=raw,fixtures=cases,
                convention='[s i]/<s i>, [b0 b1]=1, normalized by product [r b_h] and the angular polarization factor')
if __name__=='__main__':print(json.dumps(main(),indent=2))
