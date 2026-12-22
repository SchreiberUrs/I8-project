"""Labelled endpoint rigid-spin mixing current. Two six-denominator terms and direct examples."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from hashlib import sha256
from pathlib import Path
import hard_bare_mark as h

HERE=Path(__file__).resolve().parent
PINS={"hard_bare_mark.py":"a113aeeaae62b6859f922bd44305b7ee6f01ff3609e8ce9e5ef2222dcf66b00e",
      "ghost_mark_reduction.py":"629202265b8be5ed58c5ea31f6140696add45501c5723b10a3f59e457648c5b7",
      "hard_raw_line.py":"bc0e8309d7a3fca6c4d2c98c32051ae5de053f49ceb876080060fc5bade4d320"}
def main():
    for name,pin in PINS.items(): assert sha256((HERE/name).read_bytes()).hexdigest()==pin
    hs,fs=h.raw.prepare(0,0,0); total=[defaultdict(Q),defaultdict(Q)]; counts=[0,0,0]
    rule=h.r.cut.quadrature(); src=289
    for o in permutations(h.labels):
        if (HERE/"STOP").exists(): raise SystemExit("STOP")
        ys=[defaultdict(Q),defaultdict(Q)]
        for p,w in rule:
            for t,z in enumerate(h.collapsed(hs,fs,o,p,src)):
                for k,c in z.items(): ys[t][k]+=w*c
        for t,z in enumerate(ys):
            for k,c in z.items(): total[t][k]+=c
            counts[t]+=bool(h.r.clean(z))
        y=h.s.add((1,ys[0]),(1,ys[1])); counts[2]+=bool(y)
        if o in (h.labels,(5,4,8,2,0),(8,4,5,0,2)):
            direct=defaultdict(Q)
            for p,w in rule:
                for k,c in h.differentiated(hs,fs,o,p,src).items(): direct[k]+=w*c
            assert h.r.clean(direct)==y
    print("contributing orders per term and sum",counts)
    print("120 orders, two pinches",*[sorted(h.r.clean(z).items()) for z in total])
    print("total",sorted(h.s.add((1,total[0]),(1,total[1])).items()))
if __name__=="__main__":main()
