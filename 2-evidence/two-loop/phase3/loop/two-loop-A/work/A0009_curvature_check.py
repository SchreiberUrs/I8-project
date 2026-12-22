"""Independent physical one-leg check of the source cost census. Branch the
actual Spin(11) curvature modules at their first two longitudinal layers using
Spin(9), then subtract the raising-map image for the independent plane SL(2).
"""
from itertools import product,combinations,combinations_with_replacement
from collections import Counter
from functools import cache
from A0009_soft_cost import leg,weights
import json
U=[(0,)*4]+[tuple(k*int(i==j) for i in range(4)) for j in range(4) for k in (-2,2)]
S=list(product((-1,1),repeat=4))
def ten(A,B):
    r=Counter()
    for u,c in A.items():
        for v,d in B.items():r[tuple(a+b for a,b in zip(u,v))]+=c*d
    return r
def minus(a,b):
    x=a.copy();x.subtract(b);assert min(x.values(),default=0)>=0;return +x
def slice(c,k):return Counter({v[1:]:z for v,z in c.items() if v[0]==k})
def main():
    V=Counter(U);s=Counter(S);one=Counter({(0,)*4:1})
    F=weights(combinations(U,3));H=minus(weights(combinations_with_replacement(U,2)),one)
    R=minus(ten(V,s),s)
    sym3=minus(weights(combinations_with_replacement(U,3)),V)
    rank2spin=minus(ten(weights(combinations_with_replacement(U,2)),s),ten(V,s))
    normal={'h':H,'A':F,'p':R}
    low={'A':weights(combinations(U,4))+weights(combinations(U,2)),
         'h':minus(ten(V,H),sym3),'p':minus(ten(V,R),rank2spin)}
    layers={k:ten(V,c) for k,c in normal.items()}
    out={}
    for kind,alpha,w in [('extra',2,1),('mid',1,0),('small',2,0)]:
        table=[]
        for t in range(13):
            species=[] if t<2 else (['p'] if t%2 else (['A'] if t==2 else ['A','h']))
            b=t-2*w-2*alpha;c=Counter()
            for z in species:
                T=normal[z]
                if w:
                    L=low[z] if t=={'A':2,'h':4,'p':3}[z] else layers[z]
                    c+=minus(slice(L,b),slice(T,b-2))
                else:c+=slice(T,b)
            assert c==leg(kind,t),(kind,t,sum(c.values()),sum(leg(kind,t).values()))
            table.append(sum(c.values()))
        out[kind]=table
    return dict(character_checks=39,Spin9_screen_dimensions=[sum(q.values()) for q in (H,F,R)],dimensions=out)
if __name__=='__main__':print(json.dumps(main(),indent=2))
