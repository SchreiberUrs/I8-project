"""Entire transverse spin-zero contraction of the protected-locus contact by exact polarization."""
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from pathlib import Path
from time import perf_counter
import json
from B10_killing_contact import solve,W
from B10_upper_spin_exact import matrix
def main():
    start=perf_counter();prior=W/'B10-killing-contact.json';source=json.loads(prior.read_bytes())['results'][0]
    nodes={0:Q(source['raw_upper'])}
    for j in (-1,1,-2,2,-3,3,-4,4):
        nodes[j]=Q(solve(normal=(j,1))['raw_upper'])
        print('node',j,'seconds',round(perf_counter()-start,1),flush=True)
    pts=sorted(nodes);vand=matrix([[Q(t**j) for j in range(9)] for t in pts])
    coeff=[Q(str(z)) for z in vand.solve(matrix([[nodes[t]] for t in pts])).entries()]
    df=lambda k:prod(range(k,0,-2))
    strict=sum(c*(-1)**((8-j)//2)*Q(df(j-1)*df(7-j),105) for j,c in enumerate(coeff) if not j%2)
    haar=Q(128,315)*strict
    assert coeff[0]==nodes[0]
    dst=W/'B10-killing-haar.json';src=(Path(__file__),W/'B10_killing_contact.py',prior)
    vals=[nodes[0],strict,haar]
    dst.write_text(json.dumps(dict(node_rule='B(n+t*s)/16 with all common normal slots rotated together',nodes={str(j):str(z) for j,z in nodes.items()},
      coefficients=list(map(str,coeff)),full_three_metric=str(strict),Haar=str(haar),
      residues={str(p):[v.numerator*pow(v.denominator,-1,p)%p for v in vals] for p in (1009,1013,65537)},
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print([v.denominator for v in vals],sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

