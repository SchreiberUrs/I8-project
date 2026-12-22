"""An excess on every five-bottom path of deficient momentum rank."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path
import bottom_supercut as b

HERE=Path(__file__).resolve().parent
PIN="8ebd689609d3272465c77dcc3a0466057ac08716ca902e9e3e42bcf21946901b"


def nodes(legs,point):
    run=[(0,)*5]
    for h in legs: run.append(tuple(x+y for x,y in zip(run[-1],h)))
    mean=[Q(sum(x*u for x,u in zip(col,point)),sum(point)) for col in zip(*run)]
    return [tuple(x-y for x,y in zip(z,mean)) for z in run]


def leaf(p,q):
    h=tuple(y-x for x,y in zip(p,q))
    pivot=next(i for i in range(5) if h[i])
    axes=[i for i in range(5) if i!=pivot]
    def proj(i,u):
        return h[pivot]*int(i==u)-int(i==pivot)*h[u]
    two={}
    scale=h[pivot]**2
    for i,j in combinations(range(5),2):
        two[2**i+2**j]=tuple(proj(i,u)*proj(j,v)-proj(i,v)*proj(j,u)
                               for u,v in combinations(axes,2))
    null=b.c.columns_basis(b.slash_columns(h),True)
    end=[x+y for x,y in zip(b.slash_columns(p),b.slash_columns(q))]
    rows=[(b.c.lin(end,v),(0,)*6) for v in null]
    rows += [(end[m],two.get(m,(0,)*6)) for m in range(32) if m.bit_count()<=2]
    relation=b.c.columns_basis(tuple(scale*x for x in e[:32])+z+
                               tuple(scale*x for x in e[32:]) for e,z in rows)
    assert len(relation)==19
    return relation


def run(legs,t,sign):
    ns=nodes(legs,(1,2,3,4,5,6))
    mom=[tuple(a[:4])+(a[4]+sign*t,)+(0,0,0,0,-sign*Q(t,2),t) for a in ns]
    den=lcm(*(Q(x).denominator for p in mom for x in p))
    mom=[tuple(int(x*den) for x in p) for p in mom]
    excess=[]
    for j,(p,q) in enumerate(zip(mom,mom[1:])):
        part=leaf(p,q)
        if j: total,e=b.sew(total,part); excess.append(e)
        else: total=part
    return tuple(excess)


if __name__=="__main__":
    assert sha256((HERE/"bottom_supercut.py").read_bytes()).hexdigest()==PIN
    E=b.c.r.cut.basis
    for legs in ((E[0],E[1],E[2],E[3],E[0]),
                 (E[0],E[1],E[2],E[3],(1,0,1,0,0)),
                 (E[0],E[1],E[2],(1,1,0,0,0),(0,1,1,0,0))):
        print("rank",len(b.c.columns_basis(legs)),"excess by signed regular displacement",
              [run(legs,1,sg) for sg in (1,-1)],flush=True)

