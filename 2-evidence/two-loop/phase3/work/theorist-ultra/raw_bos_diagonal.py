"""Constant physical projection and embedding for the full neutral even CJS operator."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import raw_spin_diagonal as spin
v,pf,B,s,r,ct=spin.v,spin.pf,spin.B,spin.s,spin.r,spin.ct
bp=pf.bp


def project(z):
    Z=pf.screen(z,False); tr=bp.tr(Z)
    if not tr: return Z
    for i in pf.E:
        j=r.dual(i)
        if i<=j:
            k=B.sym(i,j); Z[k]=Z.get(k,0)-Q(tr,6)
    n=B.sym(10,10); Z[n]=Z.get(n,0)+Q(tr,2)
    Z=r.clean(Z); assert not bp.tr(Z)
    return Z


def embed(z):
    assert not bp.tr(z)
    out=z.copy(); val=z.get(B.sym(10,10),0)
    if val: out[B.sym(4,9)]=-Q(val,2)
    return out


def extras(z,phi):
    plus={}; minus={}
    for i in pf.E:
        a=z.get(B.sym(4,i),0)
        if a: plus=s.add((1,plus),(-a,ct.exterior({16:1},ct.ins(i,phi))))
    for i,j in combinations(pf.E,2):
        k,sg=B.wedge((9,i,j))
        a=z.get(k,0)*sg
        if not a: continue
        for w in pf.E:
            x=ct.ins(r.dual(w),phi)
            I,sg=B.wedge((i,j))
            y=sum(b*B.inner(J,I) for J,b in x.items())*a*sg
            if y:
                u=B.sym(9,w); minus[u]=minus.get(u,0)+y
    return s.add((1,plus),(1,minus))


def diagonal(z,h,a,F):
    X=s.add((8,pf.expected(project(z),False,h,a,Q(1))))
    phi={k^512:c for k,c in F}
    return s.add((1,embed(X)),(1,extras(z,phi)))


def check(h,a):
    c=v.hc.form(h,a); F=tuple(s.derivative(h+(0,)*6,c,1).items()); phi={k^512:v for k,v in F}
    for j in bp.allC+bp.allH:
        z={j:Q(1)}
        assert project(embed(project(z)))==project(z)
        expected=diagonal(z,h,a,F)
        actual=spin.flat(F,False,z)
        assert expected==actual,(j,expected,actual)
        assert not project(extras(z,phi)) and not extras(embed(project(z)),phi)
        assert not extras(extras(z,phi),phi)
    print("full bosonic projection and residual two maps",h,a,flush=True)


if __name__=="__main__":
    check((1,0,0,0,0),(0,1,0,0,0))
    check((1,1,1,1,0),(-2,0,-1,-2,0))

