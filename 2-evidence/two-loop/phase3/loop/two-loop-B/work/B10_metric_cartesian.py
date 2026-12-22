"""Open Cartesian moment replay: independent signed Gram-Schmidt lengths and rotation-averaged elliptic Gaussians."""
from fractions import Fraction as Q
from functools import cache
from math import comb,factorial as fac
from pathlib import Path
from hashlib import sha256
from random import Random
import json
W=Path(__file__).resolve().parent

@cache
def poch(x,n):
    result=Q(1)
    for i in range(n):
        result*=x+i
    return result

@cache
def circle(c,s):
    if c%2 or s%2:
        return Q()
    return Q(fac(c)*fac(s),4**((c+s)//2)*fac(c//2)*fac(s//2)*fac((c+s)//2))

def qr_target(a,b,c,d):
    # x=r e, y=t e+s e_perp.  r^2~Gamma(nu/2), s^2~Gamma((nu-1)/2),
    # E(t^(2j))=(1/2)_j. The direction e is in the physical two-frame.
    if (a+b)%2 or (c+d)%2:
        return Q()
    out=Q()
    n=(a+b)//2
    for j in range(c+1):
        for k in range(d+1):
            if (j+k)%2:
                continue
            m=(j+k)//2
            ang=circle(a+c-j+k,b+j+d-k)
            if not ang:
                continue
            value=ang*(-1)**j*comb(c,j)*comb(d,k)*fac(n)*poch(Q(1,2),(c+d)//2-m)*poch(Q(1,2),m)
            d2=sum((Q(1,1+i) for i in range(n)),Q())+sum((Q(2,1+2*i) for i in range(m)),Q())
            out+=value*d2
    return out

@cache
def elliptic_column(a,b):
    # Expansion in cosine, sine and the two variance eigenvalues.
    terms=[]
    for j in range(a+1):
        for k in range(b+1):
            y=j+k
            x=a+b-y
            if x%2 or y%2:
                continue
            coeff=(-1)**j*comb(a,j)*comb(b,k)*poch(Q(1,2),x//2)*poch(Q(1,2),y//2)
            terms.append((a-j+k,b+j-k,x//2,y//2,coeff))
    return terms

def main():
    src=W/'B10-metric-samples.json'
    tab=json.loads(src.read_bytes())['tables']
    rng=Random(1048613)
    tests=active=0
    counts={}
    for h in (2,4,6,8,10,12,13):
        nodes=[(Q(16,16+i)**2,Q(16,16+j)**2,Q(w)) for i,j,w in tab[str(h)]]
        @cache
        def moments(i,j):
            return sum(w*(u**i*v**j) for u,v,w in nodes)
        def read(a,b,c,d):
            return sum(q*z*circle(cp+sp,cq+sq)*moments(i+k,j+l)
                       for cp,cq,i,j,q in elliptic_column(a,b)
                       for sp,sq,k,l,z in elliptic_column(c,d))
        data={(2*k,0,0,2*(h-k)) for k in range(h+1)}
        for degree in range(h+1):
            for _ in range(12 if h>=8 else 6):
                x=rng.randrange(2*degree+1)
                a=rng.randrange(x+1)
                c=rng.randrange(2*degree-x+1)
                data.add((a,x-a,c,2*degree-x-c))
        for exps in sorted(data):
            val=qr_target(*exps)
            assert val==read(*exps),(h,exps,val,read(*exps))
            active+=bool(val)
        counts[h]=len(data)
        tests+=len(data)
    out=dict(tests=tests,nonzero=active,by_table=counts,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (src,Path(__file__))})
    dst=W/'B10-metric-cartesian.json'
    dst.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(tests,active,sha256(dst.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
