"""Exact polynomial chart of the seven-leg simple-normal CJS cut."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,product
from math import comb,factorial,prod
from pathlib import Path
import json
import sys
import seven_leg_pfaffian as v

HERE=Path(__file__).resolve().parent
PIN="e01e085269f4acf4fa9283e5368a60755cf7a53ff804cbb85e06846cb8f93aaf"
p=v.pf
pairs=list(combinations(range(21),2))
edges=tuple(range(5))


def simplex(n):
    x=[-50+10*j+n[j] for j in edges]
    return tuple([60+x[0]]+[x[j]-x[j-1] for j in range(1,5)]+[-x[4]])


def abscissa(point):
    den=sum(point)
    return tuple(-Q(sum(point[j+1:]),den) for j in edges)


def seed(x):
    return 4*x[0]*x[4]*(1+x[0])*(1+x[1])


def values(point):
    x=abscissa(point)
    _,P,_=v.make(p.order,point,p.seed,p.left,p.right,with_matrix=True)
    return tuple(seed(x)*P[i][j] for i,j in pairs)


def shifted_binomial(i,d):
    z=[Q(1)]
    for h in range(d):
        out=[Q(0)]*(len(z)+1)
        for j,c in enumerate(z):
            out[j]+=(50-10*i-h)*c; out[j+1]+=60*c
        z=out
    return [c/factorial(d) for c in z]


def construct():
    grid=[tuple(s.count(j) for j in edges) for d in range(6)
          for s in combinations_with_replacement(edges,d)]
    samples={}
    for n in grid: samples[n]=values(simplex(n))
    monomials=defaultdict(lambda:[Q(0)]*len(pairs))
    for a in grid:
        Z=[Q(0)]*len(pairs)
        for n in product(*(range(d+1) for d in a)):
            c=(-1)**(sum(a)-sum(n))*prod(comb(ai,ni) for ai,ni in zip(a,n))
            Z=[x+c*y for x,y in zip(Z,samples[n])]
        active=[(j,x) for j,x in enumerate(Z) if x]
        for powers in product(*(enumerate(shifted_binomial(i,d)) for i,d in enumerate(a))):
            m,coeffs=zip(*powers); c=prod(coeffs)
            if c:
                col=monomials[m]
                for j,x in active: col[j]+=c*x
    rows=[{} for _ in pairs]
    for m,col in monomials.items():
        for i,x in enumerate(col):
            if x: rows[i][m]=x
    return rows


def eval_table(rows,x):
    cache={}
    out=[]
    for row in rows:
        val=0
        for key,a in row.items():
            if key not in cache: cache[key]=prod(z**i for z,i in zip(x,key))
            val+=a*cache[key]
        out.append(val)
    return tuple(out)


def save(rows):
    data=[[[*m,str(x)] for m,x in sorted(row.items())] for row in rows]
    (HERE/"seven-pfaffian.json").write_text(json.dumps(data,separators=(',',':'))+'\n',encoding="utf-8")


def load():
    data=json.loads((HERE/"seven-pfaffian.json").read_text(encoding="utf-8"))
    return [{tuple(entry[:5]):Q(entry[-1]) for entry in row} for row in data]


if __name__=="__main__":
    assert sha256((HERE/"seven_leg_pfaffian.py").read_bytes()).hexdigest()==PIN
    rows=construct() if "--construct" in sys.argv else load()
    for point in ((1,2,3,4,5,6),(3,1,4,1,5,9),(8,2,8,1,8,2),(1,1,1,1,1,1)):
        assert eval_table(rows,abscissa(point))==values(point)
    degrees=[max((sum(m) for m in z),default=-1) for z in rows]
    print("nonzero rows",sum(bool(r) for r in rows),"total monomials",sum(map(len,rows)),
          "max degree",max(degrees),"max single entry terms",max(map(len,rows)),flush=True)
    if "--save" in sys.argv: save(rows)

