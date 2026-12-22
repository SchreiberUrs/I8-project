"""Four-span internal rotation on the complete odd W14 fixed-five-plane trace."""
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
import json

import seven_first_jet_spin as S
import seven_hidden_jet_rotation as R
from seven_gram_scalar_contact import reduce_rows
from fractions import Fraction
from functools import cache
from math import isqrt

prime = 1000003


def candidates(n):
    blocks = defaultdict(list)
    for size in range(7):
        for t in combinations(range(6),size):
            m = sum(1<<i for i in t)
            w = tuple(int(i in t)-int(i+3 in t) for i in range(3))
            blocks[size].append((m,w))
    pairs = defaultdict(list)
    for k, cells in blocks.items():
        for (m,u),(v,w) in product(cells,repeat=2):
            pairs[k,tuple(a+b for a,b in zip(u,w))].append(m|(v<<6))
    return [m|(v<<12) for (k,u),row in list(pairs.items())
            for m in row for v in pairs.get((n//2-k,tuple(a-b for a,b in zip((2,1,1),u))),())]


def generators():
    for j in (0,1):
        yield [(6*f+j,6*f+j+1,1) for f in range(4)]+[(6*f+j+4,6*f+j+3,-1) for f in range(4)]
    yield [(6*f+2,6*f+5,1) for f in range(4)]
    # Flavour positive roots relative to the ordered basis e0,e2,f2,f0.
    yield [(i,12+i,1) for i in range(6)]+[(18+i,6+i,-1) for i in range(6)]
    yield [(12+i,18+i,1) for i in range(6)]


def pivot(matrix, dict_rows):
    p = prime
    for row in dict_rows:
        row = {j:c%p for j,c in row.items() if c%p}
        while row:
            j = min(row)
            c = row[j]
            if j not in matrix:
                inv = pow(c,-1,p)
                matrix[j] = {i:(v*inv)%p for i,v in row.items()}
                break
            for i,v in matrix[j].items():
                d = (row.get(i,0)-c*v)%p
                if d:
                    row[i] = d
                else:
                    row.pop(i,None)


def kernels(matrix, size):
    result = []
    for free in sorted(set(range(size))-matrix.keys()):
        v = {free:1}
        for j,b in sorted(matrix.items(),reverse=True):
            val = -sum(v.get(i,0)*c for i,c in b.items() if i!=j)%prime
            if val:
                v[j]=val
        result.append(v)
    return result


def highest(n, expected):
    masks = candidates(n)
    piv = {}
    for gen in generators():
        rows = defaultdict(dict)
        for j,m in enumerate(masks):
            for a,b,c in gen:
                k,s = S.move(m,a,b)
                if s:
                    rows[k][j] = c*s
        pivot(piv,rows.values())
    vv = kernels(piv,len(masks))
    assert len(vv)==expected,(n,len(vv))
    print(n,len(masks),len(piv),flush=True)
    @cache
    def lift(x):
        r0,r1 = prime,x
        b0,b1 = 0,1
        while r1>isqrt(prime//2):
            q,r = divmod(r0,r1)
            r0,r1 = r1,r
            b0,b1 = b1,b0-q*b1
        assert abs(b1)<=isqrt(prime//2)
        return Fraction(r1,b1)
    sections = [{masks[j]:lift(x) for j,x in v.items()} for v in vv]
    for sec in sections:
        for gen in generators():
            vals = {}
            for m,x in sec.items():
                for a,b,c in gen:
                    k,s = S.move(m,a,b)
                    if s:
                        R.add(vals,k,c*s*x)
            assert not vals
    return sections,dict(degree=n,size=len(masks),rank=len(piv),free=[min(set(v)-piv.keys()) for v in vv])


def dual(z):
    full = (1<<24)-1
    return S.change({full^m:R.sg(m,full^m)*x for m,x in z.items()},[(j,-1) for j in range(3)])


def run():
    v6,r6 = highest(6,1)
    v10,r10 = highest(10,2)
    vv = v6+v10+list(map(dual,v10))+list(map(dual,v6))
    out = []
    for name,perm in [('2,-1,-1',[(0,1),(1,-1),(2,-1)]),('1,1,-2',[(2,-1),(0,1),(1,1)])]:
        rows = defaultdict(dict)
        for j,v in enumerate(vv):
            q = S.change(v,perm)
            w = R.wedge(R.broken(),q)
            for n,c in R.broken().items():
                for m,x in q.items():
                    if m&n==n:
                        R.add(w,m^n,R.sg(n,m^n)*x*c)
            for m,c in w.items():
                rows[m][j] = c
        exact = {m:[v.get(j,0) for j in range(len(vv))] for m,v in rows.items()}
        witness,ker = reduce_rows(exact,len(vv))
        print(name,len(witness),ker,flush=True)
        out.append(dict(label=name,rotation_rank=len(witness),kernel=ker,
                        minor=[[m,list(map(str,v))] for m,v in witness]))
    (Path(__file__).parent/'seven-gram-first-rotation.json').write_text(json.dumps(dict(
          prime=prime,highest_checks=[r6,r10],rotation=out)))


if __name__=='__main__':
    run()
