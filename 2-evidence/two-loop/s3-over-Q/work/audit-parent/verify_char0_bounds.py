"""Independent finite witnesses for the char0 audit. Reads fixture data and the moment-only source prefix."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, lcm, prod
from pathlib import Path
from collections import Counter
from functools import lru_cache
import json, os, time
import numpy as np

A=Path(__file__).resolve().parent
P=A.parent/"strategy/agent-B/stages/package-v1.1"
assert not (A/"inbox/STOP").exists()
assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1

def triples(h):
    return [(i,j,h-i-j) for i in range(h+1) for j in range(h-i+1)]

def sign(u):
    return (-1)**sum(b<a for i,a in enumerate(u) for b in u[i+1:])

def pattern_degrees(m):
    # A designated vector slot is fixed. Its input fixes Sp versus Sm. Other sites are forced.
    ends=[(1,1,1),(1,0,0),(0,1,0),(0,0,1)] # gamma=1
    counts=Counter();degrees=set()
    for left,right in product(ends,repeat=2):
        hubs=int(sum(left)==3)+int(sum(right)==3)
        for q in range(10):
            J=B=slot=0;ok=True
            for i,n in enumerate(m):
                outgoing=left[i]
                for _ in range(n):
                    incoming=1-outgoing
                    if slot==q:outgoing=1-incoming
                    else:
                        outgoing=incoming;J+=incoming;B+=1-incoming
                    slot+=1
                ok &= (outgoing!=right[i])
            if ok and B+1+(2-hubs)==7:
                degrees.add(J+1+2*hubs+(2-hubs));counts[q]+=1
    return max(counts.values()),degrees

def minor_terms(h):
    orders=[(s,sign(s)) for s in permutations(range(5))]
    det={}
    for indices in combinations(range(10),5):
        mask=sum(1<<i for i in indices)
        det[mask]=sum(sg*prod(h[r][s[j]] for j,r in enumerate(indices)) for s,sg in orders)
    return [(mask,(-1)**(sum(i for i in range(10) if mask>>i&1)-10)*v*det[1023^mask])
            for mask,v in det.items() if v and det[1023^mask]]

def jacobians(m,terms):
    # Laplace expansion along the first five of the ten columns, rows in label order.
    out=Counter();wh=(1<<10)-1
    v=((-2,1),(1,-2),(1,1))
    weights={r:prod(x**k*y**(n-k) for (x,y),n,k in zip(v,m,r)) for r in product(*(range(n+1) for n in m))}
    for first in combinations(range(10),m[0]):
        x=sum(1<<i for i in first)
        for second in combinations([i for i in range(10) if not x>>i&1],m[1]):
            y=sum(1<<i for i in second);z=wh^x^y
            d=sum(co*weights[((s&x).bit_count(),(s&y).bit_count(),(s&z).bit_count())] for s,co in terms)
            out[abs(d)]+=1
    return out

@lru_cache(None)
def dirichlet(t):
    odd=lambda k:prod(range(1,2*k,2))
    return F(prod(odd(i) for i in t),odd(sum(t)+1))

def denominators(m,e,jac):
    rows=[]
    for h in range(9):
        Fh=lcm(*(prod(factorial(a+k) for a,k in zip(m,t)) for t in triples(h)))
        # On the simplex, 1-x_a=x_b+x_c. Every mixed moment is an integral combination
        # of the pure moments at this same degree; d=0 includes every pure one.
        Th=lcm(*((dirichlet(tuple(a+k for a,k in zip(e,t)))/4).denominator for t in triples(h)))
        rows.append(F(jac,Fh*Th).denominator)
    return lcm(*rows)

def norm2(v):return sum(z*z for z in v)

def area2(h,v):
    return sum((h[i]*v[j]-h[j]*v[i])**2 for i,j in combinations(range(5),2))

def check_tables(ns,shape,e):
    t=ns["x_table"](shape);p=ns["P"]
    # Independent homogeneous expansion of the three (x-1) powers, using x0+x1+x2=1.
    # Rational cache over (degree exponent / exponent of 1-x) keeps the full check inexpensive.
    @lru_cache(None)
    def expanded(n,d):
        if not any(d):return dirichlet(tuple(a+b for a,b in zip(e,n)))/4
        i=next(i for i,x in enumerate(d) if x);rest=list(d);rest[i]-=1
        result=F(0)
        for j in range(3):
            if j!=i:
                u=list(n);u[j]+=1;result-=expanded(tuple(u),tuple(rest))
        return result
    count=0
    for h in range(9):
        for l in range(h+1):
            for n,d in product(triples(l),triples(h-l)):
                f=expanded(n,d);idx=sum(x*9**j for j,x in enumerate(n+d))
                assert int(t[idx])==f.numerator*pow(f.denominator,-1,p)%p
                count+=1
    return count

def path_checks(ns,H):
    p=ns["P"];count=0
    for m in range(6):
        legs=(0,6,2,8,9)[:m];table=ns["path_moments"](legs)
        for v in ((1,2,3,4,5),(-2,1,-1,3,2),(0,1,0,0,1)):
            prefixes=[];b=0
            for j in legs:
                b+=sum(x*y for x,y in zip(v,H[j]));prefixes.append(b)
            for k in range(9):
                # Integral of (v.qbar)^k from the ordinary complete homogeneous power series.
                powers=[1]+[0]*k
                for val in prefixes:
                    for d in range(1,k+1):powers[d]+=val*powers[d-1]
                exp=F(factorial(k)*powers[k],factorial(k+m))
                out=0
                for alpha in ns["BYDEG"][k]:
                    multi=factorial(k)//prod(factorial(i) for i in alpha)
                    out+=multi*prod(x**d for x,d in zip(v,alpha))*int(table[ns["KCODE"][alpha]])
                assert out%p==exp.numerator*pow(exp.denominator,-1,p)%p
                count+=1
    return count

def run():
    t0=time.process_time()
    z=np.load(P/"released_tests.npy",allow_pickle=False);assert np.issubdtype(z.dtype,np.integer) and z.shape==(262,8,8)
    h=[list(map(int,r[:4]))+[0] for r in z[0]]+[[0,0,0,0,1]]
    h.append([-sum(r[j] for r in h) for j in range(5)])
    assert (z[:,:,:4]==z[0,:,:4]).all()
    terms=minor_terms(h)
    k2=max(norm2([sum(row[j] for i,row in enumerate(h) if s>>i&1) for j in range(5)]) for s in range(1024))
    neutral=max(prod(area2(h[i],list(map(int,r[4:]))+[0]) for i,r in enumerate(row)) for row in z)
    charged=[]
    for o in (1,2):
        c=0
        for q in range(4):
            unit=[int(i==q) for i in range(5)];v=unit.copy()
            if o==2:v[4]=h[9][q]
            rad=neutral*area2(h[9 if o==1 else 8],unit)*norm2(v)
            c+=isqrt(rad)+int(isqrt(rad)**2<rad)
        charged.append(c)
    # Use a different package prime from the source checker's spot checks; no compiled code is loaded.
    os.environ["I8_PRIME"]="67108819"
    src=(P/"i8theta.py").read_text().split("# ------------------------------------------------------------------ compiled kernel")[0]
    ns={"__file__":str(P/"i8theta.py"),"__name__":"audit_moments"};exec(compile(src,"frozen-moments","exec"),ns)
    rows=[];dx=1;total=F(0);slots=0
    for shape in ((1,6,6),(2,5,6),(3,4,6),(3,5,5),(4,4,5)):
        m=tuple(x-1 for x in shape);e=tuple(5-x for x in m)
        hist=jacobians(m,terms);assert set(hist)=={0,243}
        order=4 if len(set(shape))==2 else 2
        count=hist[243]*prod(factorial(v) for v in m)//order
        assert count*order==hist[243]*prod(factorial(v) for v in m)
        pattern,degs=pattern_degrees(m);assert degs=={8}
        mass=dirichlet(e)/(4*prod(factorial(v) for v in m))
        den=denominators(m,e,243);dx=lcm(dx,den);total+=count*243*pattern*mass
        slots+=check_tables(ns,shape,e)
        rows.append(dict(shape=shape,jac_hist=dict(hist),canonical=count,patterns=pattern,mass=str(mass),denominator=den))
    samples=path_checks(ns,h)
    bounds=[int(16*k2**4*total*c*dx) for c in charged]
    threshold=2*sum(bounds);minimum=60000000**5
    assert dx==15559084148402995200000 and total==648 and k2==34 and charged==[424317,247012]
    assert threshold==289441026783050282544197635198156800000 and minimum>threshold
    return dict(shapes=rows,dirichlet_entries=slots,path_direction_degrees=samples,neutral_area_product_squared=neutral,
                charged=charged,k2=k2,weight=str(total),DX=dx,factor_primes=[q for q in range(2,28) if dx%q==0 and all(q%i for i in range(2,isqrt(q)+1))],
                orientation_numerator_bounds=bounds,twice_signed_bound=threshold,five_prime_floor=minimum,
                surplus=minimum-threshold,coverage_factor=str(F(minimum,threshold)),four_package_prime_upper=(2**26)**4,cpu_seconds=time.process_time()-t0)
if __name__=="__main__":print(json.dumps(run(),indent=2))
