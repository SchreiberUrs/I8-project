"""Independent exact fixtures for the generic dual-slice and weight arguments."""
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import gcd,lcm
from random import Random

def kernel(rows):
    a=[list(map(F,row)) for row in rows]
    n=len(a[0]);piv=[]
    for c in range(n):
        r=len(piv)
        row=next((i for i in range(r,len(a)) if a[i][c]),None)
        if row is None:continue
        a[r],a[row]=a[row],a[r]
        v=a[r][c];a[r]=[x/v for x in a[r]]
        for i in range(len(a)):
            if i!=r and a[i][c]:
                v=a[i][c];a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        piv.append(c)
    free=sorted(set(range(n))-set(piv))
    out=[]
    for j in free:
        v=[F(0)]*n;v[j]=1
        for i,k in enumerate(piv):v[k]=-a[i][j]
        den=lcm(*(x.denominator for x in v))
        out.append([int(x*den) for x in v])
    return out

def normalize(a):
    d=reduce(gcd,a,0)
    if not d:raise ValueError('zero linear cut')
    if next(v for v in a if v)<0:d=-d
    return tuple(x//d for x in a)

def check(n):
    rng=Random(171126+n)
    h=[[rng.randint(-16,16) for _ in range(5)] for i in range(n-1)]
    h.append([-sum(t) for t in zip(*h)])
    eq=[[int(j%5==k) for j in range(5*n)] for k in range(5)]
    eq += [[h[i][j%5] if i==j//5 else 0 for j in range(5*n)] for i in range(n)]
    V=kernel(eq)
    assert len(V)==4*n-5
    cuts=[]
    for size in range(2,n-1):
        for tail in combinations(range(1,n),size-1):
            S=(0,)+tail
            H=[sum(h[i][k] for i in S) for k in range(5)]
            cuts.append([2*sum(H[k]*v[5*i+k] for i in S for k in range(5)) for v in V])
    assert len(set(map(normalize,cuts)))==len(cuts)
    # Use two integer tangent combinations, with all denominators units over Q.
    for _ in range(100):
        ab=[[rng.randrange(-500,501) for i in V] for _ in range(2)]
        AB=[[sum(x*y for x,y in zip(vals,coeff)) for vals in cuts] for coeff in ab]
        A,B=AB
        if all(B) and len(set(F(-a,b) for a,b in zip(A,B)))==len(cuts):break
    else:raise ValueError('no pair')
    assert len(cuts)==2**(n-1)-n-1
    return n,len(V),len(cuts)

if __name__=='__main__':
    print([check(n) for n in range(3,11)])
