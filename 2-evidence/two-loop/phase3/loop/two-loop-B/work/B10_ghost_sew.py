"""Physical 3-form polarization sum and spinor-trace functional for a flux-quadratic ghost cycle."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import comb
from pathlib import Path
from random import Random
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
D=11

@cache
def mult(a,b):
    n=a
    parity=0
    while n:
        k=n & -n
        parity^=((b & (k-1)).bit_count() & 1)
        n-=k
    return a^b,(-1 if parity else 1)

def word(seq):
    m=0
    sign=1
    for k in seq:
        m,u=mult(m,k)
        sign*=u
    return m,sign

def spin(a,b,left,right):
    # Sum Gamma(e_a wedge I) left Gamma(e_b wedge I) right over the physical
    # gauge-fixed Euclidean three-form propagator I in Lambda^3 of the 11-space.
    if (1<<a)^left^(1<<b)^right:
        return 0
    exclude=(1<<a)|(1<<b)
    k=left.bit_count()
    n=11-exclude.bit_count()
    inside=(left & ~exclude).bit_count()
    wt=sum((-1)**j*comb(inside,j)*comb(n-inside,3-j)
           for j in range(4) if j<=inside and 3-j<=n-inside)*(-1)**k
    return 32*wt*word((1<<a,left,1<<b,right))[1]

def literal(a,b,left,right):
    n=0
    for I in combinations(range(11),3):
        if a in I or b in I:
            continue
        blade=sum(1<<i for i in I)
        m,w=word((1<<a,blade,left,1<<b,blade,right))
        if m==0:
            n+=32*w
    return n

@cache
def app(axes,m1,n):
    # Common external form polarizations e2 wedge e4 wedge e_n and external
    # momentum direction e0. Charge and vertex units are applied after sewing.
    F=(1<<0)|(1<<2)|(1<<4)|(1<<n)
    def chain(seq):
        arr=[]
        for i,k in enumerate(seq):
            if i: arr.append(F)
            arr.append(1<<k)
        return word(arr)
    L,x=chain(axes[:m1+1])
    R,y=chain(axes[m1+1:4])
    return x*y*spin(axes[4],axes[5],L,R)

@cache
def metric_moment(a,b):
    rows=json.loads((W/'B10-metric-samples.json').read_bytes())['tables']['3']
    return sum(Q(w)*(Q(16,16+i)**(2*a))*(Q(16,16+j)**(2*b)) for i,j,w in rows)

@cache
def contraction(m1,pairs):
    # Two z=e6+i e8 polarizations with physical O(2) averaging about axes 8,10.
    # Odd mixed terms vanish by reflections of the diagonal metric.
    coeff={}
    strict=0
    axes=[0]*6
    for js in product(range(11),repeat=len(pairs)):
        for (a,b),j in zip(pairs,js):
            axes[a]=axes[b]=j
        t=tuple(axes)
        val=Q(2*app(t,m1,6)-app(t,m1,8)-app(t,m1,10),2)
        key=(js.count(8),js.count(10))
        coeff[key]=coeff.get(key,Q())+val
        strict+=val
    assert strict==0
    return sum(v*metric_moment(*k) for k,v in coeff.items())

@cache
def partial(seq):
    if not seq:
        return (((),()),)
    i,*ss=seq
    ss=tuple(ss)
    data=[(p,(i,)+s) for p,s in partial(ss)]
    for j,k in enumerate(ss):
        data.extend((((i,k),)+p,s) for p,s in partial(ss[:j]+ss[j+1:]))
    return tuple(data)

def main():
    rng=Random(67143)
    checked=0
    for a,b in product(range(11),repeat=2):
        for k in range(3):
            L=rng.randrange(2048)
            R=L^(1<<a)^(1<<b)
            assert spin(a,b,L,R)==literal(a,b,L,R)
            checked+=1
    tables={}
    for m in range(3):
        tab={}
        for p,s in partial(tuple(range(6))):
            u=contraction(m,p)
            if u:tab[str(p)]=str(u)
        tables[m]=tab
    dest=W/'B10-ghost-sew.json'
    dest.write_text(json.dumps(dict(tables=tables,literal_three_form_tests=checked,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B10-metric-samples.json')}),
        indent=2)+'\n',encoding='utf-8')
    print(checked,list(map(len,tables.values())),sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
