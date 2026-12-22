"""A nonzero cross-minor on the entire open ordered simplex."""
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as Q
import symbolic_pfaffian as s

HERE=Path(__file__).resolve().parent
PINS={"seven-pfaffian.json":"5c38029bb91b091325709e063399b41c2fbbade6dcf50fe95e66e3ac1e3af7ae",
      "symbolic_pfaffian.py":"77fc49e0e24c89821de95b1b33d224da3089af836a43ad01ff9882fd51d90da2"}
zero=(0,)*5


def polynomial(sign,variables,shifts):
    out={zero:sign}
    for k,plus in [(j,False) for j in variables]+[(j,True) for j in shifts]:
        z=defaultdict(int,out if plus else {})
        for m,c in out.items():
            n=list(m); n[k]+=1; z[tuple(n)]+=c
        out=dict(z)
    return out


if __name__=="__main__":
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    rows=(2,1,18,20,19,0); cols=(3,4,16,14,9,5)
    data=dict(zip(s.pairs,s.load()))
    def component(i,j):
        return {m:(1 if i<j else -1)*c for m,c in data[tuple(sorted((i,j)))].items()}
    expected=((-1,(0,0,4),(0,1)),(-1,(0,4),(0,1)),
              (-1,(0,4),(0,0,2)),(1,(0,4),(0,0,1)),
              (-1,(0,3,4),(0,1)),(1,(0,4),(0,1)))
    for k,(i,j) in enumerate(zip(rows,cols)):
        assert all(not component(x,j) for x in rows[k+1:])
        assert component(i,j)==polynomial(*expected[k])
    print("cross rank 6; nonzero normalized diagonal",
          "-x0/4, -1/4, -(1+x0)(1+x2)/(4(1+x1)), (1+x0)/4, -x3/4, 1/4")

