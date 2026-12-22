"""Exterior eight-form model for the extremal three-plane six-state Ward projection."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import factorial
from collections import defaultdict
from functools import cache

def sign(a,b):
    return (-1)**sum((b%t).bit_count() for t in bits(a))
def bits(m):
    while m:
        b=m&-m
        yield b
        m^=b
def clean(v):
    return {k:x for k,x in v.items() if x}
def combo(terms):
    d=defaultdict(int)
    for a,v in terms:
        for k,x in v.items():d[k]+=a*x
    return clean(d)
def wedge(v,w):
    d=defaultdict(int)
    for i,a in v.items():
        for j,b in w.items():
            if not i&j:d[i|j]+=a*b*sign(i,j)
    return clean(d)
def power(v,n):
    a={0:1}
    for _ in range(n):a=wedge(a,v)
    return a
def star(v,n):
    full=(1<<n)-1
    return {full^m:x*sign(m,full^m) for m,x in v.items()}
def inner(v,w):
    return sum(x*w.get(m,0) for m,x in v.items())
def shift(v,n):
    return {m<<n:x for m,x in v.items()}
def mkset(n,k):
    return [sum(1<<i for i in S) for S in combinations(range(n),k)]
def omega(pairs):
    return {1<<a|1<<b:w*(1 if a<b else -1) for a,b,w in pairs}
def hol(pairs):
    # Keep the real part of the isotropic volume by counting powers of i.
    out = {}
    for selection in product((0, 1), repeat=len(pairs)):
        number_i = sum(selection)
        if number_i % 2:
            continue
        mask, coefficient = 0, (-1)**(number_i//2)
        for (a,b,w),choose_b in zip(pairs,selection,strict=True):
            bit = 1 << (b if choose_b else a)
            coefficient *= sign(mask,bit) * (w if choose_b else 1)
            mask |= bit
        out[mask] = out.get(mask,0) + coefficient
    return clean(out)
def linear_action(v,arrows):
    d=defaultdict(int)
    for m,c in v.items():
        for i,j,f in arrows:
            a,b=1<<i,1<<j
            if m&a and not m&b:
                u=m^a
                d[u|b]+=f*c*sign(a,u)*sign(b,u)
    return clean(d)
def skew(t):
    arr=[]
    for m,x in t.items():
        a,b=[i.bit_length()-1 for i in bits(m)]
        arr.extend([(a,b,x),(b,a,-x)])
    return arr
def proj_cols(cols):
    """Transpose a list of sparse columns."""
    keys=sorted(set().union(*(c.keys() for c in cols)))
    return [[col.get(k,0) for col in cols] for k in keys]
def rref(rows,n):
    ps={}
    for raw in rows:
        row=list(map(Q,raw))
        for i,v in sorted(ps.items()):
            k=row[i]
            if k: row=[a-k*b for a,b in zip(row,v)]
        if not any(row):continue
        i=next(i for i,k in enumerate(row) if k)
        row=[k/row[i] for k in row]
        for j,v in list(ps.items()):
            if v[i]:ps[j]=[a-v[i]*b for a,b in zip(v,row)]
        ps[i]=row
    ns=[]
    for j in range(n):
        if j not in ps:
            v=[Q(int(i==j)) for i in range(n)]
            for i,row in ps.items():v[i]=-row[j]
            ns.append(v)
    return ns
P=[(i,i+1,1) for i in range(0,8,2)]
J=omega(P)
C=combo([(Q(1,2),power(J,2)),(1,hol(P))])
@cache
def make_basis():
    basis=[]
    def paired(v):
        return combo([(1,v),(1,star(v,16))])
    basis.append(paired({255:1}))
    for mode in ('id','cayley'):
        v={}
        for a in mkset(8,2):
            for b in mkset(8,2):
                c=int(a==b) if mode=='id' else (C.get(a|b,0)*sign(a,b) if not a&b else 0)
                if c:v[a|((255^b)<<8)]=c*sign(b,255^b)
        basis.append(paired(v))
    mats=mkset(8,4)
    basis += [{a|a<<8:1 for a in mats},
              {a|(255^a)<<8:sign(a,255^a) for a in mats},wedge(C,shift(C,8))]
    imgs=[linear_action(C,skew({a:1})) for a in mkset(8,2)]
    basis.append(combo((1,wedge(x,shift(x,8))) for x in imgs))
    assert all(star(v,16)==v for v in basis)
    return basis

def geom_vars(kind):
    s=1 if kind=='IIB' else -1
    P4=P+[(a+8,b+8,s) for a,b,_ in P]
    PS=[(a,b,-1) for a,b,_ in P]+P4[4:]
    PZ=[(a,a+8,1) for a in range(8)]
    return P4,PS,PZ
def paired_hol(P4,k):
    """Real part of the holomorphic k-form on the selected complex directions."""
    return hol([P4[x] for x in k])
def detector_rows(kind,basis):
    P4,PS,PZ=geom_vars(kind)
    j=omega(P4)
    rows={}
    def row(k,a):
        rows[k]=[inner(v,a) for v in basis]
    row("g",hol(P4))
    row("S",hol(PS))
    row("Z",hol(PZ))
    row("neutral",power(j,4))
    for subset in combinations(range(8),4):
        u=wedge(power(j,2),paired_hol(P4,subset))
        vec=[inner(v,u) for v in basis]
        if any(vec): rows['70_'+''.join(map(str,subset))]=vec
    return rows
@cache
def invariant_basis(kind):
    base=make_basis()
    if kind!='11D': return base
    arrows=skew(J)
    gen=[(i,j+8,k) for i,j,k in arrows]+[(i+8,j,k) for i,j,k in arrows]
    ker=rref(proj_cols([linear_action(v,gen) for v in base]),len(base))
    return [combo(zip(a,base)) for a in ker]

