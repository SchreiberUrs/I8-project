"""Exact hard and equal-soft Bose counts on the stable higher longitudinal slots."""
from B5_soft_minimal_bose_char import cycles,symtrace
from itertools import permutations
from math import prod
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).parent
def coefficient(k,w,chi):
    G=[p for p in permutations(range(4)) if all((k[i],w[i])==(k[j],w[j]) for i,j in enumerate(p))]
    alpha=[3-a+b for a,b in zip(k,w)];exponent=2*sum(k)//3-2-sum(w)
    value=0
    for p in G:
        for order,n in ((1,1),(2,3),(3,2)):
            sign=(-1 if order==2 and exponent%2 else 1)
            value+=n*sign*chi(p)*prod(symtrace(alpha[c[0]],len(c),order) for c in cycles(p))
    assert value%(6*len(G))==0
    return value//(6*len(G))
def run():
    cases={'3111':lambda p:sum(p[i]==i for i in (1,2,3))-1,'3210':lambda p:1,'3330':lambda p:1,
           '3321':lambda p:2,'3300':lambda p:1 if p[2]==2 else -1,
           '2211':lambda p:1 if p[0]==0 else -1}
    # 3321 is the high-exchange-even subspace, which commutes with both raised low slots.
    out={}
    for name,chi in cases.items():
        k=tuple(map(int,name))
        out[name]={}
        for j in range(4):
            if k[j]==3 or k[j] in k[:j]:continue
            w=tuple(int(i==j) for i in range(4))
            out[name][str(k[j])]=coefficient(k,w,chi)
    src=W/'B5_soft_minimal_bose_char.py'
    d=dict(counts=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (src,Path(__file__))})
    (W/'B6-higher-low-bose.json').write_text(json.dumps(d,indent=1)+'\n')
    print(out)
if __name__=='__main__':run()


