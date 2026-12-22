"""Exact rank lower bound for the associated normal spaces of the 45 pair divisors.
Characteristic two is used only to prove independence in characteristic zero via odd pivots.
"""
from itertools import combinations
from random import Random
from hashlib import sha256
from pathlib import Path
import json
from math import comb

def inds(x):
    while x:
        bit=x&-x
        yield bit.bit_length()-1
        x^=bit

def insert(rows,x):
    while x:
        p=x.bit_length()-1
        if p in rows:x^=rows[p]
        else:
            rows[p]=x
            return True
    return False

def null(eqs,n):
    piv={}
    for r in eqs:insert(piv,r)
    out=[]
    for i in range(n):
        if i in piv:continue
        s=1<<i
        for j in sorted(piv):
            if (piv[j]&s).bit_count()&1:s^=1<<j
        assert all(not ((r&s).bit_count()&1) for r in eqs)
        out.append(s)
    return out

def ev(r,basis):
    return sum((((r&s).bit_count()&1)<<j) for j,s in enumerate(basis))

def generic(seed):
    rng=Random(seed)
    for step in range(10000):
        h=[1,2,4,8]+rng.sample([z for z in range(1,16) if z not in (1,2,4,8)],5)
        last=0
        for x in h:last^=x
        if not last or last in h:continue
        hh=[[(x>>j)&1 for j in range(4)] for x in h]
        hh.append([-sum(v) for v in zip(*hh)])
        return hh
    raise ValueError('generic hard tuple')

PAIRS=list(combinations(range(20),2))
TRIP=list(combinations(range(20),3))
P2={key:i for i,key in enumerate(PAIRS)}
P3={key:i for i,key in enumerate(TRIP)}
def wedge2(x,y):
    ans=0
    for i in inds(x):
        for j in inds(y):
            if i!=j:ans^=1<<P2[min(i,j),max(i,j)]
    return ans
def wedge3(xy,z):
    ans=0
    for s in inds(xy):
        i,j=PAIRS[s]
        for k in inds(z):
            if k!=i and k!=j:ans^=1<<P3[tuple(sorted((i,j,k)))]
    return ans
def extrow(a,b):
    return sum(b<<(len(TRIP)*j) for j in inds(a))

def normal(hh):
    h=[sum((x&1)<<j for j,x in enumerate(v)) for v in hh];n=len(h)
    H=[sum(((x>>j)&1)<<i for i,x in enumerate(h)) for j in range(4)]
    cb=null(H+[1<<(n-1)],n)
    assert len(cb)==5
    eq=[r<<(4*i) for i,r in enumerate(h)]
    eq.extend(sum(1<<(4*i+j) for i in range(n)) for j in range(4))
    # first four longitudinal momenta are respectively the four unit vectors
    eq.extend(1<<(4*i+j) for i in range(4) for j in range(i))
    vb=null(eq,4*n)
    assert len(vb)==20
    edges={(i,j):ev((h[j]<<(4*i))^(h[i]<<(4*j)),vb) for i,j in combinations(range(n),2)}
    piv={}
    for e in edges.values():insert(piv,e)
    assert len(piv)==20
    return cb,edges

def compute(seed,rev=False):
    hh=generic(seed);cb,edges=normal(hh);total={};onlyv={};hist=[];picked=[]
    pairlist=list(edges)
    if rev:pairlist.reverse()
    for i,j in pairlist:
        same=ev((1<<i)^(1<<j),cb);cs=null([same],5)
        assert len(cs)==4
        mass=edges[i,j];outside=[k for k in range(10) if k not in (i,j)]
        sub=[edges[a,b] for a,b in combinations(outside,2)]
        for a in outside:
            sub.append(edges[tuple(sorted((a,i)))]^edges[tuple(sorted((a,j)))])
        pv={};assert insert(pv,mass)
        pull=[]
        for x in sub:
            if insert(pv,x):pull.append(x)
        assert len(pull)==17
        xy=[wedge2(mass,a) for a in pull]
        triples=[wedge3(xy[s],pull[t]) for s,t in combinations(range(17),2)]
        local={}
        for v in triples:
            insert(local,v)
            insert(onlyv,v)
        assert len(local)==136
        for a,c in enumerate(cs):
            for d,v in enumerate(triples):
                q=extrow(c,v)
                if insert(total,q):picked.append([i,j,a,d])
        hist.append([i,j,len(total),len(onlyv)])
    return dict(h=hh,field=2,rank=len(total),v_rank=len(onlyv),upper_bound=5*comb(20,3),
        pair_dimension=544,hist=hist,pivots_digest=sha256(json.dumps(picked,separators=(',',':')).encode()).hexdigest())

def main():
    rr=[compute(51),compute(83,True)]
    f=Path(__file__).resolve().with_name('B9-pair-symbols.json')
    f.write_text(json.dumps(dict(checks=rr,script=sha256(Path(__file__).read_bytes()).hexdigest()),separators=(',',':'))+'\n')
    for row in rr:print(row['rank'],row['v_rank'],row['hist'][::6],flush=True)
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
