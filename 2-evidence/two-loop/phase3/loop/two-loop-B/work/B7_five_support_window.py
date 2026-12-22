"""Uniform scalar five-soft torsion window from the isotropic five-label Clifford kernel."""
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
from hashlib import sha256
import json
from B7_five_mark_hardening import shape_dim
R=Path(__file__).parent
def minimum(w):return max(0,2-w)
def cap(w,i):return 14-sum(minimum(a) for j,a in enumerate(w) if j!=i)
def main():
    for w in range(4,37):
        first=next(n for n in range(w+5) if shape_dim(w+2,n)>shape_dim(w,n))
        assert first==w-2
    # Spin3 highest multiplicities in the fibre common kernel for five Clifford labels.
    coeff=[128*(comb(16,8+b)-(comb(16,9+b) if b<8 else 0)) for b in range(9)]
    assert sum((2*b+1)*c for b,c in enumerate(coeff))==2**23
    # Necessary immediate-slice inequalities: restriction of a nonzero class that dies on
    # every single hardening must have a possible later kernel along each individual ray.
    cases=[s for s in combinations_with_replacement(range(15),5) if sum(s)%4==0 and all(a<=cap(s,i) for i,a in enumerate(s))]
    cnt={str(k):sum(sum(a)==k for a in cases) for k in sorted(set(map(sum,cases)))}
    p=R/'B7-five-support-window.json';p.write_text(json.dumps(dict(total=len(cases),by_sum=cnt,cases=cases,one_chirality_fibre_multiplicities=coeff,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_mark_hardening.py',R/'B7_five_all_mark_tails.py' if (R/'B7_five_all_mark_tails.py').is_file() else R/'B7_all_mark_tails.py')}),separators=(',',':'))+'\n')
    print(len(cases),cnt,sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
