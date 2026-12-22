"""Independent Weyl and Littlewood counts for the two extremal formal-strength blocks."""
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import comb
from collections import Counter
import hashlib
import json
from pathlib import Path

W = Path(__file__).resolve().parent


def schur_to_nine(shape):
    # Stable orthogonal restriction. These two shapes have length at most four.
    result = {}
    for nu in product(*(range(a+1) for a in shape)):
        if any(a<b for a,b in zip(nu,nu[1:])):
            continue
        boxes = [(i,j) for i,a in enumerate(shape) for j in reversed(range(nu[i],a))]
        if len(boxes)%2:
            continue
        tab = {}
        counts = [0]*len(shape)
        def fill(k):
            if k==len(boxes):
                return int(all(c%2==0 for c in counts))
            i,j = boxes[k]
            lower = tab.get((i-1,j),-1)+1
            upper = tab.get((i,j+1),len(shape)-1)
            out = 0
            for v in range(lower,upper+1):
                if v and counts[v]>=counts[v-1]:
                    continue
                counts[v]+=1
                tab[i,j]=v
                out+=fill(k+1)
                del tab[i,j]
                counts[v]-=1
            return out
        n=fill(0)
        if n:
            result[nu+(0,)*(4-len(nu))]=n
    return result


@cache
def signed_orbit(mu):
    rho=(9,7,5,3,1)
    highest=tuple(2*a+b for a,b in zip(mu,rho))
    result=[]
    for perm in permutations(range(5)):
        sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        for s in product((1,-1),repeat=5):
            vals=[(highest[i]*v-j)//2 for i,v,j in zip(perm,s,rho)]
            if vals[0]>=0:
                result.append((vals[0],tuple(vals[1:]),sign*(-1)**s.count(-1)))
    return result


def connected(mu,nu):
    # Cancel the B4 denominator in the B5 alternating character, with circle coordinate first.
    count=0
    for circle,weight,sgn in signed_orbit(mu):
        left=circle-sum(abs(x-y) for x,y in zip(weight,nu))
        if left>=0:
            count+=sgn*comb(left//2+4,4)
    return count


def reversal(mu,nu):
    # On each intervening SO(10) type tau, the actual element is the central -I_10.
    ranges=[range(mu[i+1],mu[i]+1) for i in range(4)]+[range(-mu[4],mu[4]+1)]
    return sum((-1)**(sum(tau)%2) for tau in product(*ranges)
               if all(tau[i]>=nu[i]>=abs(tau[i+1]) for i in range(4)))


def main():
    src=W/'B9-flux-blocks.json'
    result=json.loads(src.read_bytes())
    out={}
    for histogram,expected in (('0,10,0',57),('1,9,0',84)):
        rank,lam,mu=result['content_bounds'][histogram]
        lam,mu=tuple(lam),tuple(mu)
        assert sum(mu)>sum(lam)  # ambient intertwiner is absent by ordinary tensor degree
        rows=[]
        for nu,n in schur_to_nine(lam).items():
            dim=connected(mu,nu)
            tr=reversal(mu,nu)
            assert dim>=abs(tr) and (dim+tr)%2==0
            rows.append([nu,n,dim,tr])
        actual=sum(n*(dim+(-1)**sum(lam)*tr)//2 for _,n,dim,tr in rows)
        assert actual==expected==rank
        out[histogram]=dict(rank=actual,rows=rows)
    dest=W/'B9-flux-recheck.json'
    dest.write_text(json.dumps(dict(blocks=out,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (Path(__file__),src)}),separators=(',',':'))+'\n',encoding='utf-8')
    print({k:v['rank'] for k,v in out.items()},hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__=='__main__':
    main()
