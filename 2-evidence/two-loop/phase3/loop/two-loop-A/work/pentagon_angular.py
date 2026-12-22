"""Exact transverse tensor projection of a physical gravitino pentagon cut.

After putting all five lines on shell the reference denominators are constant on
the seven-dimensional transverse sphere. Interpolate the parity-even polynomial
in six squared coordinates. Its angular moments are rational tensor identities.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, lcm, prod
from pathlib import Path
from random import Random
import hashlib
import json
import os
import sys

import physical_gravitino_cut as c

WORK = Path(__file__).resolve().parent
FREE = (2,3,4,7,8,10)
BASE = 9
DEGREE = 5
CACHE = WORK / 'A0003-angular-samples.jsonl'


def reduced_projector(k, q):
    # Expand gamma_perp^a gamma_perp^b slash(k), using k^2=q^2=0.
    # Each term below has polynomial degree <=2 in k at fixed k.q.
    d = c.dot(k,q)
    assert d and c.dot(k,k) == c.dot(q,q) == 0
    K,Q = c.slash(k),c.slash(q)
    QK = Q@K
    # Bound each integer entry well within int64 before FLINT multiplications.
    assert max(map(abs,k)) < 40000 and max(map(abs,q)) < 32
    def block(a,b):
        t = d*int(a==b)*c.SIG[a] - k[a]*q[b] - q[a]*k[b]
        term = 9*t*K - d*(c.G[a]@c.G[b]@K)
        term += k[b]*(c.G[a]@QK) + k[a]*(Q@c.G[b]@K)
        return c.SIG[a]*c.SIG[b]*term
    return c.encode([[block(a,b) for b in c.AXES] for a in c.AXES]), 9*d


def transverse(t):
    # Rational stereographic parametrization with the base axis of norm -1.
    d = sum(-c.SIG[i]*x*x for i,x in zip(FREE,t))
    if 1+d == 0:
        return None
    v = {i: F(8*x,1+d) for i,x in zip(FREE,t)}
    v[BASE] = F(4*(1-d),1+d)
    result = c.vector(v)
    assert c.dot(result,result)==-16
    return result


def exponents(size):
    return sorted((e for e in product(range(1,DEGREE+1),repeat=size) if sum(e)<=DEGREE),
                  key=lambda e:(sum(e),e))


def monomial(squares, exps):
    return prod(squares[i]**e for i,e in enumerate(exps) if e)


def solve(a,b):
    n=len(a)
    m=[list(map(F,row))+[F(v)] for row,v in zip(a,b)]
    for i in range(n):
        j=next(j for j in range(i,n) if m[j][i])
        m[i],m[j]=m[j],m[i]
        d=m[i][i]
        m[i]=[u/d for u in m[i]]
        for j in range(n):
            if j!=i and m[j][i]:
                m[j]=[u-m[j][i]*v for u,v in zip(m[j],m[i])]
    return [row[-1] for row in m]


def independent_nodes(indices, exps):
    if not indices:
        return [((0,)*6,[1])]
    candidates = list(product((1,2,3,4,5,6,7),repeat=len(indices)))
    # Prefer small denominators, and shuffle ties to vary the coordinates.
    Random(681+sum(indices)).shuffle(candidates)
    candidates.sort(key=lambda x: (sum(v*v for v in x),max(x)))
    basis={}
    nodes=[]
    for values in candidates:
        t=tuple(values[indices.index(i)] if i in indices else 0 for i in range(6))
        v=transverse(t)
        if v is None:
            continue
        z=[v[FREE[i]]**2 for i in indices]
        row=[monomial(z,e) for e in exps]
        reduced=row[:]
        for pivot,b in sorted(basis.items()):
            if reduced[pivot]:
                f=reduced[pivot]
                reduced=[x-f*y for x,y in zip(reduced,b)]
        pivot=next((i for i,w in enumerate(reduced) if w),None)
        if pivot is None:
            continue
        coeff=reduced[pivot]
        basis[pivot]=[F(x,coeff) for x in reduced]
        nodes.append((t,row))
        if len(nodes)==len(exps):
            return nodes
    raise ValueError(('node rank',indices,len(nodes),len(exps)))


def moment(e):
    degree=sum(e)
    return F((-16)**degree * prod(c.SIG[i]**k*prod(range(1,2*k,2)) for i,k in zip(FREE,e)),
             prod(7+2*j for j in range(degree)))


def run():
    # Reusing a cache requires identical numerator code and fixtures.
    digest=hashlib.sha256(Path(__file__).read_bytes()+Path(c.__file__).read_bytes()).hexdigest()
    is_replay='--replay-cache' in sys.argv
    sample_cache={}
    if CACHE.is_file():
        for line in CACHE.read_text(encoding='utf8').splitlines():
            rec=json.loads(line)
            assert rec['code']==digest
            sample_cache[tuple(rec['t'])]=F(rec['value'])
    base_ps, base_ks=c.momenta(c.vector({BASE:4}))
    references=[next(q for q in base_ps if c.dot(k,q)) for k in base_ks]
    matrices=[c.pauli(p,w) for p,w in zip(base_ps,c.POLS)]
    for k,q in zip(base_ks,references):
        a,d=c.cut_projector(k,q)
        b,f=reduced_projector(k,q)
        assert a*f == b*d
    def evaluate(t, force=False):
        if any((folder/name).is_file() for folder in WORK.parents[:2] for name in ('STOP','PAUSE')):
            raise SystemExit(75)
        if t in sample_cache and not force:
            return sample_cache[t]
        v=transverse(t)
        ps,ks=c.momenta(v)
        sd=lcm(*(F(x).denominator for x in v))
        total=None
        denominator=1
        for k,q,m in zip(ks,references,matrices):
            assert c.dot(k,q)==c.dot(base_ks[ks.index(k)],q)
            K=tuple(int(sd*x) for x in k)
            n,den=reduced_projector(K,q)
            # N(sd*k)=sd*N(k).
            denominator*=sd*den
            item=n*m
            total=item if total is None else total*item
        value=F(sum(int(total[i,i]) for i in range(352)),denominator)
        if t in sample_cache:
            assert value==sample_cache[t]
        elif not is_replay:
            with CACHE.open('a',encoding='utf8') as stream:
                stream.write(json.dumps(dict(code=digest,t=t,value=str(value)))+'\n')
        sample_cache[t]=value
        return value
    coefficients={}
    for size in range(DEGREE+1):
        for indices in combinations(range(6),size):
            exps=exponents(size)
            nodes=independent_nodes(indices,exps)
            rhs=[]
            for t,row in nodes:
                v=transverse(t)
                squares=[v[i]**2 for i in FREE]
                old=sum(a*monomial(squares,e) for e,a in coefficients.items())
                rhs.append(evaluate(t)-old)
            answer=solve([row for t,row in nodes],rhs)
            for local,a in zip(exps,answer):
                e=tuple(local[indices.index(i)] if i in indices else 0 for i in range(6))
                if a:
                    coefficients[e]=a
        print('support',size,'samples',len(sample_cache),'nonzero coefficients',len(coefficients),
              file=sys.stderr,flush=True)
    assert sum(comb(6,k)*comb(5,k) for k in range(6)) == 462
    controls={}
    for t in [(1,2,-1,3,1,2),(1,3,0,2,0,1)]:
        v=transverse(t)
        actual=evaluate(t,force=True)
        assert actual==sum(a*monomial([v[i]**2 for i in FREE],e) for e,a in coefficients.items())
        controls[str(t)]=str(actual)
    witness=c.vector({2:3,7:5})
    assert sum(a*monomial([witness[i]**2 for i in FREE],e)
               for e,a in coefficients.items())==16307453952
    avg=sum(a*moment(e) for e,a in coefficients.items())
    print(json.dumps(dict(code=digest,interpolation_nodes=462,controls=controls,
                    angular_projection=str(avg),coefficients=[
                        [list(e),str(a)] for e,a in sorted(coefficients.items())]),
                    indent=2))


if __name__=='__main__':
    run()
