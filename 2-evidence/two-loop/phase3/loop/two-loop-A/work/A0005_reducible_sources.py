"""Interactively coupled diffeomorphism / reducible three-form BRST rules.
Check the source T,F,Y signs by differentiating the actual transformations
on moving, labelled cochains. Use a left odd source tau to take the variation.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import json

N=5
# 0=tau; 1..4=diffeomorphisms, 5=A, 6=c2, 7=a1, 8=a0
ODD=sum(1<<i for i in (0,1,2,3,4,6,8))
P=[[0]*N]+[[(i*7+j*5+i*j+2*j*j)%11-5 for j in range(N)] for i in range(1,9)]

def clean(pol): return {m:v for m,v in pol.items() if v}
def plus(*P):
    out=defaultdict(int)
    for u in P:
        for m,v in u.items(): out[m]+=v
    return clean(out)
def scale(c,p): return {m:c*v for m,v in p.items() if c*v}
def times(p,q):
    ans=defaultdict(int)
    for m,u in p.items():
        for n,v in q.items():
            if m&n: continue
            crossings=sum((n&ODD&((1<<j)-1)).bit_count() for j in range(9) if (m&ODD)>>j&1)
            ans[m|n]+=u*v*(-1)**crossings
    return clean(ans)
@cache
def momentum(m,j): return sum(p[j] for i,p in enumerate(P) if m>>i&1)
def der(p,j): return clean({m:v*momentum(m,j) for m,v in p.items()})
def inds(r): return list(combinations(range(N),r))
def d(form,r):
    return {I:plus(*(scale((-1)**j,der(form[I[:j]+I[j+1:]],a)) for j,a in enumerate(I))) for I in inds(r+1)}
def icon(c,form,r):
    return {I:plus(*(scale((-1)**sum(i<a for i in I),times(c[a],form[tuple(sorted((a,)+I))]))
                      for a in range(N) if a not in I)) for I in inds(r-1)}
def join(*factors):
    return {I:plus(*(scale(s,f[I]) for s,f in factors)) for I in factors[0][1]}
def rules(q):
    c,A,b2,b1,b0=q
    X=d(b2,2);I1=icon(c,X,3);I2=icon(c,I1,2);I3=icon(c,I2,1)
    sc={a:scale(-1,plus(*(times(c[j],der(c[a],j)) for j in range(N)))) for a in c}
    sA=join((1,X),(-1,d(icon(c,A,3),2)),(-1,icon(c,d(A,3),4)))
    return [sc,sA,join((1,d(b1,1)),(-1,I1)),
            join((1,d(b0,0)),(-Q(1,2),I2)),join((-Q(1,6),I3),)]

def main():
    c={a:{1<<k:((3*k+a*a+2*k*a)%13)-6 for k in range(1,5)} for a in range(N)}
    forms=[{I:{1<<bit:(sum((i+1)*(j+1) for j,i in enumerate(I))+bit**2)%13-5}
            for I in inds(r)} for bit,r in ((5,3),(6,2),(7,1),(8,0))]
    q=[c]+forms; sq=rules(q)
    perturbed=[{I:plus(v,times({1:1},u[I])) for I,v in f.items()} for f,u in zip(q,sq)]
    twice=[{I:{m>>1:v for m,v in z.items() if m&1} for I,z in u.items()} for u in rules(perturbed)]
    assert not any(poly for field in twice for poly in field.values())
    sizes=[sum(len(z) for z in f.values()) for f in sq]
    assert all(sizes)
    # The scalar source needs three distinct odd c's and one form-gauge ghost.
    scalar=sq[-1][()]
    assert scalar and all(m.bit_count()==4 for m in scalar)
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        spacetime_test_dimension=N,nonzero_first_variations=sizes,
        four_ghost_scalar_source={m:str(v) for m,v in scalar.items()},
        nonzero_second_variations=[0]*5),indent=2))

if __name__=='__main__':
    main()
