"""Conserved-source test on rational on-shell smoothings of the five-Pauli cut."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
from math import comb,factorial,prod
from pathlib import Path
import sys
import rs_null_flux as r

HERE=Path(__file__).resolve().parent
initial,outstate=47,289
order=tuple(range(5))
point=(1,2,3,4,5,6)
forms=r.forms_for((1,2,3,4,0))


def combine(terms):
    out=defaultdict(int)
    for a,z in terms:
        for k,c in z.items():
            out[k]+=a*c
    return r.clean(out)


def dotvec(p,v):
    return sum(p[r.dual(i)]*c for i,c in v.items())


def divergence(p,state):
    out=defaultdict(int)
    for j,c in state.items():
        v,m=divmod(j,32)
        out[m]+=p[r.dual(v)]*c
    return r.clean(out)


def trace(state):
    out=defaultdict(int)
    for j,c in state.items():
        v,m=divmod(j,32)
        for n,a in r.blade((v,),m):
            out[n]+=a*c
    return r.clean(out)


def slash(p,state):
    return combine((a,r.operate(state,lambda j:r.lift_gamma(i,j)))
                   for i,a in enumerate(p) if a)


def shell_read(t):
    nodes=[r.cut.scale(Q(1,sum(point)),z) for z in r.cut.routed(order,point)]
    dual=r.cut.smoothing(r.cut.basis,nodes)
    momenta=[tuple(a)+tuple(t*t*x for x in b)+(t,) for a,b in zip(nodes,dual)]
    # Correct just the vector part of each endpoint by an even O(t^2) term.
    # f0.p=a_0 never vanishes on this interior simplex point.
    def tester(v,p):
        return {v:1,5:-p[r.dual(v)]/p[0]}
    left=tester(4,momenta[0])
    source={32*v+15:c for v,c in tester(1,momenta[5]).items()}
    assert not dotvec(momenta[0],left)
    for pos in range(5,-1,-1):
        p=momenta[pos]
        assert not dotvec(p,dict(enumerate(p)))
        assert not divergence(p,source),("current",pos,t)
        # On a conserved source the Feynman-gauge pole numerator equals slash p A^{-1}.
        chi=r.operate(source,r.retract)
        field={j:Q(c,9) for j,c in slash(p,chi).items()}
        full=combine((Q(a,81),r.operate(source,lambda j:r.prop(i,j)))
                     for i,a in enumerate(p) if a)
        assert field==full and not divergence(p,field) and not trace(field) and not slash(p,field)
        if pos:
            f=forms[pos-1]
            h=tuple(x-y for x,y in zip(p,momenta[pos-1]))
            source=combine((a,r.operate(field,lambda j:r.vertex((i,)+f[1:],j)))
                           for i,a in enumerate(h) if a)
    return sum(c*field.get(32*r.dual(v)+1,0) for v,c in left.items())


def grid_integral(orders):
    # Independent integer simplex grid from multivariate fifth forward differences.
    # No use of the 28-point interior rule. This formula includes boundary points.
    result=0
    for k in range(1,6):
        for labels in combinations_with_replacement(range(6),k):
            bary=tuple(labels.count(i) for i in range(6))
            val=sum(r.chain(o,forms,bary,initial).get(outstate,0) for o in orders)
            result+=(-1)**(5-k)*comb(10,5-k)*val
    return Q(result,81**6*factorial(10))


def main():
    for name,h in r.INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    r.crosscheck(forms)
    target=Q(-36044800,453789)
    assert Q(r.chain(order,forms,point,initial)[outstate],21**5*81**6)==target
    vals={t*t:(shell_read(Q(t))-shell_read(Q(-t)))/(2*t) for t in range(1,14)}
    extracted=sum(val*prod(Q(-j,i-j) for j in vals if j!=i) for i,val in vals.items())
    assert extracted==target
    rule=r.cut.quadrature()
    coefficient=[]
    for o in permutations(order):
        coefficient.append(sum(w*Q(r.chain(o,forms,bary,initial).get(outstate,0),sum(bary)**5*81**6)
                               for bary,w in rule))
    assert coefficient[0]==-Q(5504,2835)
    assert sum(bool(x) for x in coefficient)==32
    assert sum(coefficient)==-Q(24448,945)
    assert grid_integral([order])==coefficient[0]
    if '--full-grid' in sys.argv:
        assert grid_integral(list(permutations(order)))==sum(coefficient)
    print("physical smoothing slope",extracted,"ordered",coefficient[0],
          "nonzero orderings",sum(bool(x) for x in coefficient),"sum",sum(coefficient))


if __name__=="__main__":
    main()
