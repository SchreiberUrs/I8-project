"""Ordinary rational mass-safe momentum sites of ranks four to seven through the four-plane jet."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from time import perf_counter
from hashlib import sha256
import json
import physical_gravitino_cut
from flint import fmpq_mat
from A0013_angular_transfer import controls
def scale(a,b):return tuple(a*x for x in b)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def inner(a,b):return sum(a[i]*b[i+4]+b[i]*a[i+4] for i in range(4))
def total(ps):return tuple(map(sum,zip(*ps)))
def at(l,t):return (l[0]*t[0],l[0]*t[1],0,0,l[1]*t[1],-l[1]*t[0],0,0)
def masses(ps):
    return [inner(z,z) for k in range(2,len(ps)//2+1) for ss in combinations(ps,k) for z in [total(ss)]]
def rank(ps):return fmpq_mat([[str(a) for a in p] for p in ps]).rank()
def hard(n):
    for seed in range(123,1300):
        rng=Random(seed);ls=[tuple(rng.randint(-4,4) for _ in range(2)) for i in range(n-2)]
        ts=[tuple(rng.randint(-4,4) for _ in range(2)) for i in range(n-2)]
        w=[tuple(-sum(a[i]*b[j] for a,b in zip(ls,ts)) for j in range(2)) for i in range(2)]
        ps=[at(a,b) for a,b in zip(ls+[(1,0),(0,1)],ts+w)]
        if rank(ps[:4])==4 and all(masses(ps)) and all(any(p) and not inner(p,p) for p in ps):
            assert not any(total(ps));return seed,ps
    raise ArithmeticError('hard point')
def regular(ps,b,t,h):
    def one(p,w):
        return add(add(p,scale(t,w)),scale(-t*t*inner(w,w)/(2*inner(p,h)),h))
    q=[one(p,w) for p,w in zip(ps[:-2],b[:-2])];K=scale(-1,total(q));x=one(ps[-2],b[-2])
    z=scale(inner(K,K)/(2*inner(K,x)),x);return q+[z,add(K,scale(-1,z))]
def main():
    st=perf_counter();rows=[];cnt=0;tests=0;digest=sha256()
    # A nondegenerate three-space in the four tangent normal dimensions, nested in this order.
    W=[(0,0,1,0,0,0,1,0),(0,0,1,0,0,0,-1,0),(0,0,0,1,0,0,0,1)]
    for n in range(6,10):
        seed,p=hard(n);ps=[tuple(map(Q,q)) for q in p]
        h=next(q for i in range(1,20) for j in range(1,20) for q in [at((1,i),(1,j))] if all(inner(a,q) for a in ps))
        for r in range(1,min(3,n-5)+1):
            b=[(Q(0),)*8 for j in range(n-1)]
            for i in range(n-5):b[i+4]=tuple(sum((i+1)**j*w[t] for j,w in enumerate(W[:r])) for t in range(8))
            b.append(scale(-1,total(b)));assert rank(b)==r and all(not inner(a,w) for a in ps for w in b)
            assert regular(ps,b,Q(0),h)==ps
            # At t=0, K' and x' are normal, so the derivative of K^2/(2K.x) vanishes.
            # This verifies the two reconstructed charged derivatives, including the last leg.
            K=scale(-1,total(ps[:-2]));dK=scale(-1,total(b[:-2]));x=ps[-2];dx=b[-2]
            assert inner(K,K)==2*inner(K,x) and not inner(K,dK) and not inner(dK,x) and not inner(K,dx)
            assert add(dK,scale(-1,dx))==b[-1]
            den=4093;num=0;small=None
            for a in (-2,-1,1,2):
                q=regular(ps,b,Q(a,den),h)
                assert rank(q)==4+r and not any(total(q)) and all(not inner(z,z) for z in q)
                ms=masses(q);assert all(ms);num+=len(ms);small=min([abs(v) for v in ms]+([small] if small else []))
                digest.update(str([[str(i) for i in v] for v in q]).encode());cnt+=1;tests+=len(ms)
            rows.append(dict(arity=n,normal_rank=r,full_rank=4+r,hard_seed=seed,mass_tests=num,smallest_absolute_test_mass=str(small)))
    print(json.dumps(dict(rays=len(rows),ordinary_sites=cnt,all_subset_mass_checks=tests,rows=rows,
        rational_chart_sha256=digest.hexdigest(),parameters=['-2/4093','-1/4093','1/4093','2/4093'],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':controls();main()

