"""Degree-six mass orbit sums on explicitly liftable conserved five-plane frames."""
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
import json
import random

import numpy as np


prime = 1009
edges = list(combinations(range(7), 2))


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in a[1:]])
               for j,x in enumerate(a[0]))


def frame(seed):
    rng = random.Random(seed)
    points = [[rng.randrange(-8,9) for _ in range(3)] for _ in range(7)]
    cols = [[1, sum(x*x for x in u), *u] for u in points]
    masses = [0]*7
    for offset,scale in [(0,1),(1,2)]:
        block = cols[offset:offset+6]
        for i in range(6):
            masses[i+offset] += scale*(-1)**i*det(block[:i]+block[i+1:])
    assert all(sum(masses[i]*cols[i][j] for i in range(7))==0 for j in range(5))
    if any(t%prime==0 for t in masses):
        return None
    return [masses[i]*masses[j]*sum((a-b)**2 for a,b in zip(points[i],points[j]))%prime
            for i,j in edges]


def molien():
    total = 0
    for g in permutations(range(7)):
        tr = []
        h = list(range(7))
        value = [1]
        for d in range(1,7):
            h = [g[i] for i in h]
            tr.append(sum({h[i],h[j]}=={i,j} for i,j in edges)-sum(i==v for i,v in enumerate(h)))
            num = sum(tr[j-1]*value[d-j] for j in range(1,d+1))
            assert num%d==0
            value.append(num//d)
        total += value[-1]
    assert total==20*factorial(7)
    return 20


def run():
    plane6 = molien()
    maps = np.array([[edges.index(tuple(sorted((g[i],g[j])))) for i,j in edges]
                     for g in permutations(range(7))])
    seeds, frames = [], []
    for seed in range(370,450):
        row = frame(seed)
        if row is not None:
            frames.append(row)
            seeds.append(seed)
        if len(frames)==19:
            break
    data = np.array(frames,dtype=np.int64)
    rng = random.Random(19007)
    basis, words, cols = {}, [], []
    for _ in range(4000):
        w = sorted(rng.choices(range(21),k=6))
        val = np.ones((19,len(maps)),dtype=np.int64)
        for i in w:
            val = val*data[:,maps[:,i]]%prime
        col = val.sum(axis=1)%prime
        v = col.copy()
        for i,b in sorted(basis.items()):
            v = (v-v[i]*b)%prime
        nz = np.flatnonzero(v)
        if len(nz):
            p = int(nz[0])
            basis[p] = v*pow(int(v[p]),-1,prime)%prime
            words.append([edges[i] for i in w])
            cols.append(col.tolist())
        if len(words)==19:
            break
    assert len(words)==19
    a = np.array(cols,dtype=np.int64).T.copy()
    d = 1
    for j in range(19):
        i = next(i for i in range(j,19) if a[i,j])
        if i!=j:
            a[[i,j]]=a[[j,i]]
            d = -d
        c = int(a[j,j])
        d = d*c%prime
        for i in range(j+1,19):
            a[i] = (a[i]-int(a[i,j])*pow(c,-1,prime)%prime*a[j])%prime
    assert d
    out = dict(molien_before_gram=plane6,prime=prime,frame_seeds=seeds,
               monomials_zero_based=words,orbit_normalization='all 5040 permutations',
               evaluation_columns=cols,determinant=d)
    (Path(__file__).parent/'seven-gram-mass-basis.json').write_text(json.dumps(out))
    print('degree-six mass polynomials:',plane6,'before Gram, minor:',d)


if __name__=='__main__':
    run()
