"""An invariant polynomial insertion for 2*d/dnu of the two-normal Wick rule."""
from fractions import Fraction as Q
from functools import cache
from math import factorial
from pathlib import Path
import hashlib
import json
from B8_nine_plane_d9 import W  # activates the project rational linear algebra
from flint import fmpq, fmpq_mat

@cache
def moment(a,b):
    # E_2 X^a Y^b, X=trace(A G), Y=det(A G)
    return Q(factorial(a+2*b+1),4**b*(2*b+1))

@cache
def derivative(a,b):
    h=a+2*b
    harmonic=sum((Q(1,j) for j in range(1,h+2)),Q(0))
    return 2*moment(a,b)*(harmonic-Q(1,1+2*b))

def indices(h):
    return [(d-2*b,b) for d in range(h+1) for b in range(d//2+1)]

def solve(h):
    I=indices(h)
    G=fmpq_mat([[fmpq(str(moment(a+c,b+d))) for c,d in I] for a,b in I])
    target=fmpq_mat([[fmpq(str(derivative(a,b)))] for a,b in I])
    weights=G.solve(target)
    assert G*weights==target
    return {k:Q(str(weights[i,0])) for i,k in enumerate(I) if weights[i,0]}

def main():
    tables={}
    for h in range(14):
        t=solve(h)
        assert all(sum(v*moment(a+i,b+j) for (i,j),v in t.items())==derivative(a,b)
                   for a,b in indices(h))
        tables[h]=[[a,b,str(v)] for (a,b),v in t.items()]
    src=[Path(__file__),W/'B9-zero-recoil.json',
         W.parents[1]/'two-loop-A/work/A0012-schwinger-check.json',
         W.parents[1]/'two-loop-A/work/A0013-angular-transfer.json',
         W.parents[2]/'work/two-loop-strategy/verify_normal_wick.py']
    dest=W/'B10-normal-trace.json'
    dest.write_text(json.dumps(dict(coefficients=tables,
        variables=['trace(A G)','det(A) det(G)'],
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in src}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('H2',tables[2],'H12',len(tables[12]),'H13',len(tables[13]),
          hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    main()
