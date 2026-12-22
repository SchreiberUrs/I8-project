"""Compress the full permutation sum and compare its soft boundary with the four-graviton pole."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path
from random import Random

from pentabox_forest import PAIRS, PERMS, ROOT, evaluate, make_kernels, verify_tensor
from pentabox_vector import gram


def cycles(p):
    remaining=set(range(len(p)))
    while remaining:
        i=next(iter(remaining))
        n=0
        while i in remaining:
            remaining.remove(i)
            i=p[i]
            n+=1
        yield n


def invariant_dimension(degree):
    terms=0
    for p in PERMS:
        edge_action=[PAIRS.index(tuple(sorted((p[i],p[j])))) for i,j in PAIRS]
        h=[1]+[0]*degree
        for k in cycles(edge_action):
            for j in range(k,degree+1):
                h[j]+=h[j-k]
        for k in cycles(p):
            for j in range(degree,k-1,-1):
                h[j]-=h[j-k]
        terms+=h[-1]
    return F(terms,len(PERMS))


def inputs(adj):
    s=gram(adj)
    v=[s[i][j] for i,j in PAIRS]
    p={k:sum(x**k for x in v) for k in (2,3,4,6)}
    # Five principal Gram minors are equal by momentum conservation.
    d=sum((-1)**sum(o[i]>o[j] for i,j in combinations(range(4),2))*prod(s[i][o[i]] for i in range(4)) for o in permutations(range(4)))
    triangle=sum((s[i][j]*s[j][k]*s[k][i])**2 for i,j,k in combinations(range(5),3))
    disjoint=sum((s[i][j]*s[k][l])**3 for (i,j),(k,l) in combinations(PAIRS,2) if len({i,j,k,l})==4)
    return [p[6],p[4]*p[2],p[3]**2,p[2]**3,d*p[2],triangle,disjoint]


NAMES=['power6','power4*power2','power3^2','power2^3','Gram4*power2','sum_triangle_squared','sum_disjoint_edge_cubes']


def reduce_columns(rows, dimension):
    mat=[list(map(F,r)) for r in rows]
    j=0
    cols=[]
    for col in range(len(rows[0])):
        pivot=next((i for i in range(j,len(mat)) if mat[i][col]),None)
        if pivot is None:
            continue
        mat[j],mat[pivot]=mat[pivot],mat[j]
        mat[j]=[v/mat[j][col] for v in mat[j]]
        for i in range(len(mat)):
            if i!=j and mat[i][col]:
                mat[i]=[x-mat[i][col]*y for x,y in zip(mat[i],mat[j])]
        cols.append(col)
        j+=1
    assert len(cols)==dimension,(cols,dimension)
    return cols


def solve(rows,values):
    n=len(rows)
    m=[[*map(F,r),v] for r,v in zip(rows,values)]
    for j in range(n):
        i=next(i for i in range(j,n) if m[i][j])
        m[j],m[i]=m[i],m[j]
        m[j]=[v/m[j][j] for v in m[j]]
        for i in range(n):
            if i!=j and m[i][j]:
                m[i]=[x-m[i][j]*y for x,y in zip(m[i],m[j])]
    return [r[-1] for r in m]


def four(a,b):
    stu=(2*a,2*b,-2*(a+b))
    return F(438*sum(x**6 for x in stu)-53*prod(stu)**2,48*5791500)


def main():
    import sys
    rng=Random(106)
    sites=[tuple(rng.randint(-10,10) for _ in range(5)) for _ in range(15)]
    degree=int(invariant_dimension(6))
    raw=[inputs(x) for x in sites]
    col=reduce_columns(raw,degree)
    rows=[[r[i] for i in col] for r in raw]
    kept=reduce_columns(list(zip(*rows)),degree)
    kernels=make_kernels()
    vals=[sum(evaluate(kernels,sites[i])[0]) for i in kept]
    coeff=solve([rows[i] for i in kept],vals)
    def sextic(adj):
        data=inputs(adj)
        return sum(c*data[i] for c,i in zip(coeff,col))
    for x in sites:
        assert sextic(x)==sum(evaluate(kernels,x)[0])
    for t in range(7):
        assert 4*sextic((1,t,1,0,0))==four(1,t)
    out=dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),forest_sha256=sha256((ROOT/'pentabox-forest.json').read_bytes()).hexdigest(),
             dimension=degree,features=[NAMES[i] for i in col],coefficients=list(map(str,coeff)),sites=sites,
             unisolvent=[sites[i] for i in kept],soft_binary_sextic='4*S6(a,b,a,0,0) = four_point(2a,2b,-2a-2b)',
             test_count=len(sites))
    if '--save' in sys.argv:
        (ROOT/'pentabox-bose.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out)

if __name__=='__main__':
    main()

