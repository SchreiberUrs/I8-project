"""Independent nonplanar cut using the strict CJS three-point Ward construction."""
import A0005_seven_cut as checks
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json

def nonplanar(t):
    la,st=checks.LA,checks.ST
    w=checks.add(st[0],1,st[1],t)
    b=-F(checks.det(la[0],la[3]),checks.det(la[2],la[3]))
    dvec=checks.add(la[0],-1,la[2],-b)
    d=F(dvec[0],la[3][0])
    assert checks.scale(la[3],d)==dvec
    return checks.EXT+[(la[0],w),(checks.scale(la[0],t),st[1]),
             (checks.add(la[0],t,la[1],-1),st[1]),
             (checks.scale(la[2],b),w),(la[2],checks.add(w,b,st[2],-1)),
             (dvec,w),(la[3],checks.add(w,d,st[3],-1))]

def main():
    checks.cut=nonplanar
    checks.VTX=[[(4,1),(7,1),(9,1)],[(0,1),(4,-1),(5,1)],[(1,1),(5,-1),(6,1)],
                [(2,1),(7,-1),(8,1)],[(3,1),(9,-1),(10,1)],[(6,-1),(8,-1),(10,-1)]]
    checks.TYPES=['M','A','M','A','A','M']
    out=[]
    for t in (2,3,4):
        for neg in combinations(range(4),2):
            z,n,ratios=checks.run(t,neg)
            assert all(r==F(-1,32) for r in ratios)
            out.append((t,neg,str(z),n))
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),runs=out),indent=2))
if __name__=='__main__':
    main()
