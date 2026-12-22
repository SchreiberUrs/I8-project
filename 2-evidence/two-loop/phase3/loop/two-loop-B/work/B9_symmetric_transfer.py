"""Division-free simple-pole conversion on every symmetric traceless external representation."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import hashlib,json
from random import Random
W=Path(__file__).resolve().parent
def K(j):return Q((-1)**j*comb(2*j,j+1),2**j)
def read(coeff,s):
    return [None]+[K(j)*sum(comb(a,j)*(-s)**(a-j)*v for a,v in enumerate(coeff) if a>=j) for j in range(1,len(coeff))]
def inv(v,s):
    return [None]+[sum(comb(j,a)*s**(j-a)*v[j]/K(j) for j in range(a,len(v))) for a in range(1,len(v))]
def direct(coeff,s):
    # Expand -s-(X+Y)^2/2 and select X^(j+1)Y^(j-1) coefficient in ordinary polynomial arithmetic.
    p={(0,0):1};out={}
    for v in coeff:
        for e,c in p.items():out[e]=out.get(e,Q(0))+v*c
        nxt={}
        for (a,b),c in p.items():
            for i,k,d in ((0,0,-s),(2,0,-Q(1,2)),(1,1,-1),(0,2,-Q(1,2))):
                key=(a+i,b+k);nxt[key]=nxt.get(key,Q(0))+d*c
        p=nxt
    return [None]+[out.get((i+1,i-1),Q(0)) for i in range(1,len(coeff))]
def main():
    rng=Random(8004);cnt=0
    for l in range(23):
        for s in (Q(0),Q(2),Q(7,3),Q(-4)):
            a=[Q(rng.randrange(-11,12),rng.randrange(1,8)) for _ in range(l//2+1)]
            v=read(a,s);assert v==direct(a,s) and inv(v,s)[1:]==a[1:];cnt+=1
    a=[0]*10+[180**10];s=Q(3);v=direct(a,s)
    assert inv(v,s)[1:]==a[1:]
    path=W/'B9-symmetric-transfer.json'
    path.write_text(json.dumps(dict(independent_checks=cnt,K=[str(K(j)) for j in range(1,12)],
        ten_metric_read=[str(z) for z in v[1:]],only_nonzero_nonambient_coefficient=str(a[-1]),
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),
                W/'B9-zero-recoil.json',W/'B9-angular-ranks.json',W/'B9-pole-circuit.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(cnt,[str(k) for k in v[1:3]],a[-1],hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
