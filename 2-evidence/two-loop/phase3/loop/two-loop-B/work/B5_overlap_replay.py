"""Six rational evaluations of the collinear-to-rank-two map."""
from B5_overlap_hook import ARCH,main
from fractions import Fraction as F
import json
def verify():
    data=json.loads((ARCH/'seven-exact-81-functional.json').read_bytes())
    cov=list(map(F,data['normalized_target_reads']))
    vals=[main(i) for i in range(6)]
    for row,c in zip(vals,cov):
        assert row==[0,0,-F(6,5)*c,0,0,-F(12,5)*c]
    assert any(cov)
    return vals
if __name__=='__main__':verify()
