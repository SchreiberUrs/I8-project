"""Five minimal longitudinal degrees on the opposite hard pair: exact spinor-bundle orbital page."""
from itertools import product,combinations
from collections import Counter
from math import comb,prod
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
R=Path(__file__).resolve().parent
def orbit(v):
    if len(set(map(abs,v)))<len(v):return None,0
    ix=sorted(range(len(v)),key=lambda i:abs(v[i]),reverse=True)
    sg=(-1)**sum(a>b for j,a in enumerate(ix) for b in ix[j+1:])
    s=[abs(v[i]) for i in ix];s[-1]*=(-1)**sum(x<0 for x in v)
    return tuple(s),sg
def rho(n):return tuple(range(2*n-2,-1,-2))
def dim(q):
    t=rho(len(q));v=[x+y for x,y in zip(q,t)]
    r=prod(F(v[i]**2-v[j]**2,t[i]**2-t[j]**2) for i,j in combinations(range(len(v)),2))
    assert r.denominator==1
    return r.numerator
def syms(k):
    spin=[v for v in product((-1,1),repeat=7) if prod(v)==1];rr=rho(7)
    V=[{(0,)*7:1}]
    for n in range(1,k+1):
        z=Counter()
        for a in range(1,n+1):
            for lam,c in V[n-a].items():
                for w in spin:
                    v,s=orbit([x+r+a*b for x,r,b in zip(lam,rr,w)])
                    if s:z[tuple(x-y for x,y in zip(v,rr))]+=s*c
        assert all(v>=0 and v%n==0 for v in z.values())
        V.append({q:v//n for q,v in z.items() if v})
        assert sum(dim(q)*a for q,a in V[-1].items())==comb(63+n,n)
    return V
def main():
    reps=syms(5);out=[]
    for k,types in enumerate(reps):
        for mu,c in types.items():
            # BWB uses highest weights of the dual fibre. Either handedness
            # of K leads to the outer-conjugate D8 answer.
            lam=(-16-k,*mu[:-1],-mu[-1]);rr=rho(8)
            xx=[x+y for x,y in zip(lam,rr)];v,s=orbit(xx)
            if not s:continue
            i=sum(xx[a]+b*xx[h]<0 for a,h in combinations(range(8),2) for b in (-1,1))
            l=tuple(x-y for x,y in zip(v,rr));q=5-k
            out.append(dict(k=k,q=q,i=i,total=i+q,h=i+q-8,D7=mu,D8=l,c=c,dim=dim(l)))
    for h in (1,2,3):
        print('transferred',h,[(z['k'],z['i'],z['D8'],z['dim'],z['c']) for z in out if z['h']==h],flush=True)
    p=R/'B7-five-soft-zero-grade.json';p.write_text(json.dumps(dict(sym=[[list(q)+[c] for q,c in d.items()] for d in reps],orbital=out,inputs={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
