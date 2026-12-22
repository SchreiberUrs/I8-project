"""Independent cut transport, exact rank and simplex checks for the bosonic line."""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,permutations,product
from math import comb,factorial
from pathlib import Path
import bosonic_null_flux as b
import charge_sewing as sew

HERE=Path(__file__).resolve().parent
INPUTS={"bosonic_null_flux.py":"9766c5fe8d9f1d0bdf089b5486cd39ce89c579e85885f49ee665438b8aa65836",
        "charge_sewing.py":"87abd480dfbbdaf0f0ae10176cb301e41aa86696b4c3cf5bde18d22bf8f8e045"}
forms=b.r.forms_for((1,2,3,4,0))
order=tuple(range(5))
point=(1,2,3,4,5,6)
labels=list(combinations(range(5),3))
init=b.wedge((0,1,2))[0]
out=b.wedge((7,8,9))[0]


def tester(I,p):
    # Conserve every index of the external three-current on the exact smooth cut.
    vec=[((i,1),(5,-p[b.r.dual(i)]/p[0])) for i in I]
    z=defaultdict(Q)
    for seq in product(*vec):
        inds,vals=zip(*seq)
        m,c=b.wedge(inds)
        if c:
            z[m]+=c*vals[0]*vals[1]*vals[2]
    return b.r.clean(z)


def shell(t,I,J):
    nodes=[b.r.cut.scale(Q(1,sum(point)),z) for z in b.r.cut.routed(order,point)]
    dual=b.r.cut.smoothing(b.r.cut.basis,nodes)
    mom=[(*a,*(t*t*x for x in w),Q(t)) for a,w in zip(nodes,dual)]
    z=tester(I,mom[5])
    for j in range(4,-1,-1):
        h=tuple(x-y for x,y in zip(mom[j+1],mom[j]))
        nxt=defaultdict(Q)
        for i,val in enumerate(h):
            if not val: continue
            f,sgn=b.wedge((i,)+forms[j][1:])
            if not sgn: continue
            for state,c in z.items():
                for axis,a in enumerate(mom[j] if state<0 else mom[j+1]):
                    if a:
                        for k,co in b.step(f,axis,state):
                            nxt[k]+=c*val*a*sgn*co/6
        z=b.r.clean(nxt)
    return sum(v*c*b.inner(r,s) for r,v in tester(J,mom[0]).items() for s,c in z.items() if s>0)


def coeff(o,p):
    v=b.chain(o,forms,p,init)
    return sum(v.get((out,cs),0) for cs in (1,3,5))


def main():
    for name,h in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    selected=Q(1600,21609)
    for t in (-2,-1,0,1,2):
        assert shell(t,(0,1,2),(2,3,4))==t*selected
    histogram=Counter()
    for o in permutations(order):
        cols=[]
        for I in labels:
            z=b.chain(o,forms,point,b.wedge(I)[0])
            cols.append(tuple(sum(z.get((b.lowered(b.wedge(J)[0])[0],d),0) for d in (1,3,5)) for J in labels))
        histogram[len(sew.columns_basis(cols))]+=1
    assert histogram=={1:110,2:10},histogram
    grid=0
    # Four tangential insertions remain. The five-simplex moments have denominator 9!.
    for k in range(1,5):
        for word in combinations_with_replacement(range(6),k):
            p=tuple(word.count(i) for i in range(6))
            grid+=(-1)**(4-k)*comb(9,4-k)*sum(coeff(o,p) for o in permutations(order))
    full=Q(grid,6**5*factorial(9))
    correct={j:v for (k,j),v in b.integral(permutations(order),init).items() if k==out}
    assert correct=={1:Q(16,945),3:Q(67,17280),5:Q(1,4480)}
    assert full==sum(correct.values())==Q(53,2520)
    print("smoothing slope",selected,"ordered ranks",histogram,
          "integrated CS sectors",correct,"sum",full)


if __name__=='__main__':
    main()
