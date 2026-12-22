"""Compute the complete marked rank-three polynomial ceiling and its released scalar compatibility."""
from itertools import product,permutations
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import numpy as np
from clebsch_exact_detector import input_columns,gz,hc
from clebsch_upper_projection import cov

def character():
    # Six indistinguishable scalar momenta with at least two powers each.
    # Only weights within distance two of (6,6,6) enter the GL3 alternant.
    D={(0,0,0,0):1}
    alphas=[(a,b,c) for a,b,c in product(range(9),repeat=3) if 2<=a+b+c<=6]
    for alpha in alphas:
        nxt=dict(D)
        for (n,a,b,c),v in D.items():
            for i in range(1,7-n):
                x,y,z=a+i*alpha[0],b+i*alpha[1],c+i*alpha[2]
                if max(x,y,z)>8 or x+y+z>16:break
                k=n+i,x,y,z;nxt[k]=nxt.get(k,0)+v
        D=nxt
    rho=(2,1,0);out=[]
    for d in range(2,7):
        v=0
        for p in permutations(range(3)):
            sign=(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
            target=tuple(6+rho[i]-rho[p[i]] for i in range(3))
            for a in range(d+1):
                for b in range(d+1-a):
                    c=d-a-b
                    v+=sign*D.get((6,target[0]-a,target[1]-b,target[2]-c),0)
        out.append(v)
    return out

def main():
    for p,v in hc.PINS.items():assert sha256(p.read_bytes()).hexdigest()==v
    d=hc.archive(hc.DUAL,"d2-section-columns.json");A=np.array(d["common_factor_input"],dtype=object)
    J,den=input_columns(); S=np.array([[Q(x) for x in row] for row in d["local_scalar_lifts"]],dtype=object)
    beta=np.array(list(map(Q,d["weights"])),dtype=object);c=np.array(list(map(Q,gz("local-data")["particular"])),dtype=object)
    dims=character();print("marked degree 2 through 6, total",dims,sum(dims),flush=True)
    assert sum(dims)==cov.rank(A,1009)==cov.rank(A,1013)
    assert not np.any(A@J[:,:364]) and not np.any(A@(c-S@beta))
    print("140 common rows attain the ceiling; 364 homogeneous columns and the particular-minus-scalar combination vanish",flush=True)
if __name__=="__main__":main()

