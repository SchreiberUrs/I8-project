"""Exact positive transverse kinetic metrics for the bounded-degree normal derivative."""
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path
from time import perf_counter
import hashlib
import json
from B10_normal_trace import W,indices,fmpq,fmpq_mat

@cache
def single(a,b):
    n=a+b
    return Q((-1)**b*comb(2*n,n)*comb(n,b),4**n)

@cache
def homogeneous(a,b):
    terms={}
    for i in range(a+1):
        for j in range(b+1):
            k=i+2*j
            terms[k]=terms.get(k,Q(0))+single(i,j)*single(a-i,b-j)
    return terms

def original(a,b):
    return (-1)**b*comb(a+b,b)*sum((Q(1,i) for i in range(1,a+b+1)),Q(0))

def solve(h):
    I=indices(h)
    pts=[(i,j) for d in range(h+1) for i in range(d//2+1) for j in (d-i,)]
    stretch=[Q(16,16+i)**2 for i in range(h+1)]
    tab=[[u**j for j in range(h+1)] for u in stretch]
    def val(a,b,i,j):
        d=a+2*b
        return sum(c*tab[i][k]*tab[j][d-k] for k,c in homogeneous(a,b).items())
    alpha=fmpq_mat([[fmpq(str(val(a,b,i,j))) for i,j in pts] for a,b in I])
    v=fmpq_mat([[fmpq(str(original(a,b)))] for a,b in I])
    sol=alpha.solve(v)
    assert alpha*sol==v
    w=[Q(str(c)) for c in sol.entries()]
    assert sum(w)==0
    if h:
        assert sum(t*(stretch[i]+stretch[j]) for t,(i,j) in zip(w,pts))==2
    return [[i,j,str(c)] for (i,j),c in zip(pts,w)]

def main():
    t=perf_counter();tables={h:solve(h) for h in range(1,14)}
    dest=W/'B10-metric-samples.json'
    dest.write_text(json.dumps(dict(inverse_metric_eigenvalue='(16/(16+i))^2',tables=tables,
       inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B10-normal-trace.json')}),
       separators=(',',':'))+'\n',encoding='utf-8')
    print(len(tables[12]),sum(Q(w)!=0 for _,_,w in tables[12]),tables[2],
          perf_counter()-t,hashlib.sha256(dest.read_bytes()).hexdigest())

if __name__=='__main__':
    main()
