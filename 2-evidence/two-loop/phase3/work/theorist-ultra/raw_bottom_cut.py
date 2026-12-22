"""Compare unprojected RS two-ended jets to the eight-state physical endpoint spaces."""
from collections import Counter,defaultdict
from itertools import permutations
from hashlib import sha256
from pathlib import Path
import physical_factors as pf
import central_torsion as ct
r=pf.r
HERE=Path(__file__).resolve().parent
PIN="aa5ee866d9eb81e42bcced5fa3df15981490cf5440ebe34b024155a189d04b9e"
point=(1,2,3,4,5,6)


def chain(o,forms,nodes,j):
    base={j:1}; der={}
    for pos in range(5,-1,-1):
        d=defaultdict(int,r.apply_prop(der,nodes[pos]))
        r.add_columns(d,base,lambda k:r.prop(10,k))
        der=r.clean(d)
        base=r.apply_prop(base,nodes[pos])
        if pos:
            f=forms[o[pos-1]]
            base=r.operate(base,lambda k:r.vertex(f,k))
            der=r.operate(der,lambda k:r.vertex(f,k))
        if not base and not der: break
    return base,der


def bottom(z,p):
    # Physical endpoint subspace at p in L: x in Ann(p), spinor proportional to p.
    if not z: return True
    if any(not 5<=j//32<10 or (j%32).bit_count()!=1 for j in z): return False
    a=next(i for i in range(5) if p[i])
    X=[z.get(32*(5+i)+2**a,0) for i in range(5)]
    return not sum(i*j for i,j in zip(X,p)) and all(
        z.get(32*(5+i)+2**j,0)*p[a]==x*p[j] for i,x in enumerate(X) for j in range(5))


def transpose(rows):
    dual=defaultdict(dict)
    for j,z in rows.items():
        v,k=divmod(j,32)
        J=32*r.dual(v)+31-k
        sign=ct.pairing_sign(31-k)
        for out,c in z.items(): dual[out][J]=c*sign
    return dict(dual)


def inspect(o,polar):
    nodes=r.cut.routed(o,point)
    forms=r.forms_for(polar)
    maps=[{},{}]
    for j in range(352):
        if pf.twice_rs_weight(j)<1: continue
        for m,z in enumerate(chain(o,forms,nodes,j)):
            if z: maps[m][j]=z
    report=[]
    for M in maps:
        left=sum(not bottom(z,nodes[0]) for z in M.values())
        T=transpose(M)
        right=sum(not bottom(z,nodes[-1]) for z in T.values())
        report.append((sum(len(z) for z in M.values()),left,right))
    return tuple(report)


if __name__=="__main__":
    assert sha256((HERE/"physical_factors.py").read_bytes()).hexdigest()==PIN
    cyclic=(1,2,3,4,0)
    cases=((tuple(range(5)),cyclic),((2,0,3,4,1),cyclic),((2,4,0,3,1),cyclic),
           (tuple(range(5)),(1,0,0,0,0)),(tuple(range(5)),(1,2,0,0,1)))
    for o,polar in cases:
        print(o,polar,inspect(o,polar),flush=True)
    import sys
    if "--survey" in sys.argv:
        c=Counter()
        for o in permutations(range(5)):
            data=inspect(o,cyclic)
            c[tuple(tuple(bool(n) for n in row) for row in data)]+=1
        print("cyclic 120 orders: nonzero entries and incompatible left/right columns",c,flush=True)

