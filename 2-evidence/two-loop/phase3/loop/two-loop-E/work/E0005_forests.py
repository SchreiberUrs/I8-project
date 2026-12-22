"""Three proper one-hard subgraphs and ordered-contact controls.

Taylor jets are taken formally at zero external momenta with a nonzero
hard invariant. This checks the local forest operations, not a loop integral.
"""
from fractions import Fraction as F
from math import comb
import json


def mul(a,b,n):
    return [sum(a[i]*b[j-i] for i in range(max(0,j-len(b)+1),min(j,len(a)-1)+1))
            for j in range(n+1)]


def series(a,x,z,m,h):
    # (a+2 t x+t^2 z)^-m through t^h; a is a nonzero squared hard momentum.
    coeff=[F(0)]*(h+1)
    for j in range(h+1):
        for l in range((h-j)//2+1):
            p=j+l
            coeff[j+2*l]+=F((-1)**p*comb(m+p-1,p)*comb(p,l),a**(m+p))*(2*x)**j*z**l
    denom=[F(1)]
    for _ in range(m): denom=mul(denom,[a,2*x,z],h)
    assert mul(denom,coeff,h)==[F(1)]+[F(0)]*h
    return coeff


def main():
    # Routing a=k^2, b=l^2, c=(k+l)^2 with k.l=x. Angles are already
    # projected onto the rotational scalar. All M/R0 wave factors are common.
    a,b,x=5,10,3
    c=a+b+2*x
    h=5
    # Proper cycle containing the A path and the shared line, B external
    # to the subgraph. Factor the spectator's three propagators afterwards.
    tA=mul([0,F(x,a**3)],series(a,x,b,1,h),h)
    tB=mul([0,F(x,b**3)],series(b,x,a,1,h),h)
    # The third cycle consists of both long paths. The short shared line
    # supplies its external momentum s=k+l. k.l=-a+k.s.
    ks=a+x
    tC=mul([F(-a,a**3),F(ks,a**3)],series(a,-ks,c,3,1),1)
    raw=F(x,a**3*b**3*c)
    contracted=[F(1,2*a**3*b**3),-F(1,2*a*a*b**3*c),-F(1,2*a**3*b*b*c)]
    assert sum(contracted)==raw and all(contracted)
    forests=[sum(tA)/b**3,sum(tB)/a**3,sum(tC)/c]
    assert all(forests) and raw-sum(forests)
    # All three proper one-loop cycles share at least one edge pairwise.
    A=set(range(3));B=set(range(3,6));C={6}
    subs=[A|C,B|C,A|B]
    assert all(x&y and not x<=y and not y<=x for i,x in enumerate(subs) for y in subs[i+1:])
    print(json.dumps(dict(squared_momenta=[a,b,c],mixed_product=x,
        three_contacts=list(map(str,contracted)),uncontracted=str(raw),
        forest_taylor_degrees=[5,5,1],one_hard_Taylor_rows=[list(map(str,z)) for z in (tA,tB,tC)],
        co_graph_insertions=list(map(str,forests)),scalar_forest_remainder=str(raw-sum(forests)),
        external_attachment_multiplier_for_each="0",overlapping_proper_forests=3,
        scope="homogeneous zero-centred routed forest on the scalarized overall hard kernel; no finite graph value"),indent=2))


if __name__=="__main__":
    main()
