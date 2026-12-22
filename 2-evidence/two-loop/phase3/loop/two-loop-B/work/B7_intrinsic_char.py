"""Independent GL2-highest Spin11-to-Spin7 characters and first intrinsic k=4 model."""
from fractions import Fraction as F
from math import comb,prod
from itertools import permutations,product,combinations
from functools import cache
from pathlib import Path
from hashlib import sha256
import json
R=Path(__file__).resolve().parent
def weyldim(z):
    rho=(5,3,1)
    return prod(F(a,b) for a,b in zip(z,rho))*prod(F(z[i]**2-z[j]**2,rho[i]**2-rho[j]**2) for i,j in combinations(range(3),2))
@cache
def free(a,b):
    return sum(comb(a-i+6,6)*comb(b-i+6,6) for i in range(min(a,b)+1))
def restrict(lam,b1,b2):
    rho=(9,7,5,3,1);x=[a+b for a,b in zip(lam,rho)];total=0
    for i,j in permutations(range(5),2):
        tail=[k for k in range(5) if k not in (i,j)];seq=[i,j]+tail
        sig=(-1)**sum(a>b for h,a in enumerate(seq) for b in seq[h+1:])
        for u,v in product((-1,1),repeat=2):
            a,b=u*x[i]-rho[0]-b1,v*x[j]-rho[1]-b2
            if a<0 or b<0 or a%2 or b%2:continue
            total+=sig*u*v*weyldim([x[t] for t in tail])*free(a//2,b//2)
    assert int(total)==total and total>=0
    return int(total)
def species(t):
    if t%2:return [[t,3,1,1,1]] if t>=3 else []
    return ([[t,2,2,2,0]] if t>=2 else [])+([[t,4,0,0,0]] if t>=4 else [])
def physical(k,w,d):
    t=2*w+2-d;alpha=3+w-k
    return sum(restrict(l,t-2*w,t-2*w-2*alpha) for l in species(t))
def padded(k,w,d):
    return sum(comb(6+h,6)*comb(8,2*k-d-2*h) for h in range(w+1) if 0<=2*k-d-2*h<=8)
def run():
    data={};w=1;k=4
    for d in range(10):
        f=padded(k,w,d);i=physical(k,w,d);assert f>=i
        data[d]=(f,i,f-i)
    assert [data[d][2] for d in range(4)]==[28,224,461,448]
    print(data,flush=True)
    p=R/'B7-k4-characters.json'
    p.write_text(json.dumps(dict(k=k,w=w,rows=data,inputs={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()}),indent=2)+'\n')
if __name__=='__main__':run()
