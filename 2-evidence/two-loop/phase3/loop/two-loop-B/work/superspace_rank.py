"""Exact little-group sum for the rank of the four-point D-term map.
All arrays are integer exterior components, with unit coordinate blades.
Polarization sums use the orthonormal 9-dimensional transverse quotient.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial, prod
from fractions import Fraction

PAIRS = ((0,1,2,3), (0,2,1,3), (0,3,1,2))
TYPES = tuple(sum(1 << i for i in c) for c in combinations(range(4), 2)) + (15,)

def orbits():
    # Occupied internal axes occur an even number of times in the scalar
    # product of the two parity-even amplitudes. Odd occupancies give zero.
    def visit(k, counts, sizes):
        if k == len(TYPES):
            if all(n in (2,3) for n in sizes):
                labels = [[] for _ in range(4)]
                idx = 3
                for mask,n in zip(TYPES, counts):
                    for _ in range(n):
                        for leg in range(4):
                            if mask >> leg & 1:
                                labels[leg].append(idx)
                        idx += 1
                mult = factorial(8) // (factorial(8-sum(counts))*prod(factorial(n) for n in counts))
                yield tuple(tuple(v) for v in labels), mult
            return
        mask = TYPES[k]
        cap = min([8-sum(counts)] + [3-sizes[j] for j in range(4) if mask>>j & 1])
        for n in range(cap+1):
            yield from visit(k+1, counts+(n,), tuple(v+n*((mask>>j)&1) for j,v in enumerate(sizes)))
    yield from visit(0, (), (0,0,0,0))

def inner(a,b):
    return sum(v*b.get(blade,0)*(-1 if blade & 1 else 1) for blade,v in a.items())

def field(p, indices):
    # p is a covector. For the 28 other modes use *_3 p; its potential
    # polarization perpendicular to p has unit length.
    plane = {1:p[0], 2:p[1], 4:p[2]} if len(indices)==3 else {6:-p[0],5:-p[1],3:p[2]}
    mask = sum(1<<i for i in indices)
    return {k|mask:v for k,v in plane.items() if v}

def interior(a,i):
    return {k^(1<<i):v*(-1)**((k% (1<<i)).bit_count()) for k,v in a.items() if (k>>i)&1}

def wedge(a,b):
    ans=Counter()
    for k,v in a.items():
        for m,w in b.items():
            if not k&m:
                inversions=sum((m % (1<<i)).bit_count() for i in range(11) if k>>i & 1)
                ans[k|m]+=v*w*(-1)**inversions
    return {k:v for k,v in ans.items() if v}

def pair(a,b):
    ab=inner(a,b)
    da=[interior(a,i) for i in range(11)]
    db=[interior(b,i) for i in range(11)]
    stress={}
    for i in range(11):
        for j in range(i,11):
            x=inner(da[i],db[j])+inner(da[j],db[i])
            if i==j:
                x -= (-1 if i==0 else 1)*ab
            if x:
                stress[i,j]=x
    return ab,stress,wedge(a,b)

def contractions(left,right):
    ab,T,U=left
    cd,S,V=right
    # trace T = (2*4-11)*(a,b); hence trace product/9 = ab*cd.
    stress=sum(v*S.get((i,j),0)*(1 if i==j else (-2 if i==0 else 2))
               for (i,j),v in T.items())-ab*cd
    return ab*cd,stress,inner(U,V)

def compute(a,b,r):
    assert a*a+b*b==r*r
    ps=[(r,r,0),(r,-r,0),(-r,-a,-b),(-r,a,b)]
    mass=[2*(-ps[i][0]*ps[j][0]+ps[i][1]*ps[j][1]+ps[i][2]*ps[j][2]) for i,j,_,_ in PAIRS]
    assert sum(mass)==0 and all(mass)
    factors=[prod(mass)//v for v in mass]
    @lru_cache(None)
    def makepair(i,u,j,v):
        return pair(field(ps[i],u),field(ps[j],v))
    sums=[[0,0] for _ in range(3)]
    count=0
    for sets,mult in orbits():
        ds=[contractions(makepair(i,sets[i],j,sets[j]),makepair(k,sets[k],l,sets[l]))
            for i,j,k,l in PAIRS]
        bottoms=[sum(d[i] for d in ds) for i in range(3)]
        trees=[sum(f*d[i] for f,d in zip(factors,ds)) for i in (1,2)]
        for i,v in enumerate(bottoms):
            for j,tree in enumerate(trees):
                sums[i][j]+=mult*v*tree
        count+=1
    return dict(masses=mass,orbits=count,projections=sums)

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]

def main():
    from itertools import product
    import json
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    # Independently count the ordered external state tuples via symmetric
    # difference. Each bottom tensor and each tree is separately invariant
    # under a reflection of an internal coordinate.
    labels=[sum(1<<j for j in item) for k in (2,3) for item in combinations(range(8),k)]
    allowed=set(labels)
    by_signature=Counter()
    for a,b,c in product(labels,repeat=3):
        d=a^b^c
        if d not in allowed:
            continue
        masks=(a,b,c,d)
        signature=tuple(sorted(sum(((m>>j)&1)<<i for i,m in enumerate(masks)) for j in range(8)))
        by_signature[signature]+=1
    generated={}
    for states,mult in orbits():
        signature=tuple(sorted(sum((j in v)<<i for i,v in enumerate(states)) for j in range(3,11)))
        assert signature not in generated
        generated[signature]=mult
    assert generated==dict(by_signature)
    data=[compute(n*n-1,2*n,n*n+1) for n in range(2,9)]
    basis=[]
    for row in data:
        s,t,u=row['masses']
        basis.append([(s*s+t*t+u*u)**3,(s*t*u)**2])
    assert len({Fraction(row['masses'][1],row['masses'][0]) for row in data})==7
    coords=[]
    denom=det(*basis[:2])
    for i in range(3):
        separate=[]
        for j in range(2):
            values=[r['projections'][i][j] for r in data]
            x=Fraction(det([values[0],basis[0][1]],[values[1],basis[1][1]]),denom)
            y=Fraction(det([basis[0][0],values[0]],[basis[1][0],values[1]]),denom)
            assert all(x*a+y*b==v for (a,b),v in zip(basis,values))
            separate.append([x,y])
        coords.append(separate)
    # Two bottom combinations cancel form exchange identically.
    mixes=((66,5,0),(-5,0,1))
    rows=[]
    for mix in mixes:
        projection=[[sum(mix[i]*coords[i][j][k] for i in range(3)) for k in range(2)] for j in range(2)]
        assert projection[1]==[0,0]
        rows.append(projection[0])
    determinant=det(*rows)
    assert determinant and rows==[[Fraction(-11823,2),210],[Fraction(525,4),5460]]
    inverse=[[rows[1][1]/determinant,-rows[0][1]/determinant],
             [-rows[1][0]/determinant,rows[0][0]/determinant]]
    for i,j in product(range(2),repeat=2):
        assert sum(inverse[i][k]*rows[k][j] for k in range(2))==int(i==j)
    print(json.dumps(dict(physical_modes=len(labels),orbits=len(generated),
        even_tuples=sum(generated.values()),fixtures=data,
        exchange_coordinates=coords,bottom_mixtures=mixes,metric_rows=rows,
        determinant=determinant,inverse=inverse),default=str,indent=2))

if __name__=="__main__":
    main()
