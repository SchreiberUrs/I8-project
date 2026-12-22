"""Exact rational nine-leg current. The direct formula is deliberately independent of the native trace kernels."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,permutations
from math import factorial,gcd,lcm,prod
from pathlib import Path
import json
P=list(combinations(range(5),2))
def sign(p):return -1 if sum(a>b for i,a in enumerate(p) for b in p[i+1:])%2 else 1
def wedge(x,y):return tuple(x[i]*y[j]-x[j]*y[i] for i,j in P)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def det3(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
def charge(z,h,k):
    a,b=P[k];iota=[0]*5;iota[a]=-z[b];iota[b]=z[a]
    x=[0]*5
    for y,(c,d) in zip(z[5:],P):
        if y and len({a,b,c,d})==4:
            e=10-a-b-c-d;x[e]+=sign((a,b,c,d,e))*y
    return tuple(x)+tuple(-y for y in wedge(h,iota))
def reads(h):
    vals=list(tuple(x)+(0,)*10 for x in h);tr={}
    for i,j,k in combinations(range(9),3):
        a=[]
        for pair in P:
            comp=tuple(t for t in range(5) if t not in pair)
            a.append(sign(pair+comp)*det3(*[[h[u][t] for t in comp] for u in (i,j,k)]))
        n=len(vals)+1;vals.append((0,)*5+tuple(a))
        for p in permutations((i,j,k)):tr[p]=n*sign(p)
    return vals+[tuple(int(i==j) for i in range(15)) for j in range(15)],tr
@lru_cache(65536)
def crossing(a,b):
    return -1 if sum((b&((1<<i)-1)).bit_count() for i in range(10) if a>>i&1)%2 else 1
def norm(y):
    y=tuple(map(F,y));d=lcm(*(q.denominator for q in y));a=tuple(int(q*d) for q in y);g=gcd(*a) or 1
    return tuple(v//g for v in a),F(g,d)
def evaluate(momentum,polarization,vector_slots,word_indices=None,physical=True):
    """Inputs are nine five-tuples of rational numbers each. Vector slots use zero-based indices.
    The optional word_indices selects terms of the displayed current for implementation tests.
    General unrepeated tuples are expensive in this direct Python implementation.
    """
    h=[tuple(map(F,z)) for z in momentum];pp=[tuple(map(F,z)) for z in polarization];vs=frozenset(vector_slots)
    if len(h)!=9 or len(pp)!=9 or any(len(t)!=5 for t in h+pp) or not vs.issubset(range(9)):raise ValueError("nine five-dimensional wave tests required")
    if any(map(sum,zip(*h))) or any(dot(h[i],pp[i]) for i in vs):raise ValueError("momentum conservation or transversality")
    if len(vs)%2:return F(0)
    b=9-len(vs);den=lcm(*(t.denominator for z in h for t in z));h=[tuple(int(t*den) for t in z) for z in h]
    data=[norm(z) for z in pp];pp=[t[0] for t in data]
    if any(not any(p) or not any(k) for p,k in zip(pp,h)) or any(not any(wedge(h[i],pp[i])) for i in range(9) if i not in vs):return F(0)
    gr=[(i in vs,h[i],pp[i]) for i in range(9)]
    if len(set(gr[i] for i in vs))!=len(vs):return F(0)
    obs,tr=reads(h);drefs=[];bas=[()];lookup={():0}
    for i in range(9):
        z={0:pp[i]+(0,)*10 if i in vs else (0,)*5+wedge(h[i],pp[i])}
        for k in reversed(range(10)):
            for m,a in tuple(z.items()):
                v=charge(a,h[i],k)
                if any(v):z[m|(1<<k)]=v
        row=[]
        for f in obs:
            vals=tuple(sorted((m,v) for m,a in z.items() if (v:=dot(a,f))))
            c=gcd(*(v for m,v in vals)) if vals else 0
            if c and vals[0][1]<0:c=-c
            key=tuple((m,v//c) for m,v in vals)
            if key not in lookup:lookup[key]=len(bas);bas.append(key)
            row.append((lookup[key],c))
        drefs.append(row)
    @lru_cache(100000)
    def part(keys):
        if len(keys)==1:return bas[keys[0]]
        j=len(keys)//2;d={}
        for s,a in part(keys[:j]):
            for t,b in part(keys[j:]):
                if not s&t:d[s|t]=d.get(s|t,0)+crossing(s,t)*a*b
        return tuple((m,v) for m,v in d.items() if v)
    @lru_cache(100000)
    def top(keys):
        l=part(keys[:4]);r=dict(part(keys[4:]))
        return sum(x*r.get(1023^s,0)*crossing(s,1023^s) for s,x in l)
    def at(fs):
        if 0 in fs:return 0
        loc=[drefs[i][abs(f)-1] for i,f in enumerate(fs)]
        if any(c==0 for k,c in loc):return 0
        return prod(c*(1 if f>0 else -1) for f,(k,c) in zip(fs,loc))*top(tuple(k for k,c in loc))
    d=json.loads(Path(__file__).with_name("current.json").read_text(encoding="utf-8-sig"))
    picked=range(len(d["words"])) if word_indices is None else word_indices
    words=[(d["words"][i],int(d["nums"][i])) for i in picked if int(d["nums"][i])]
    earlier=[sum(j in vs for j in range(i)) for i in range(9)]
    def orders(seq,rest):
        if not rest:yield seq;return
        seen=set()
        for i in rest:
            if gr[i] in seen:continue
            seen.add(gr[i]);yield from orders(seq+(i,),tuple(j for j in rest if i!=j))
    ans=0
    for p in orders((),tuple(range(9))):
        signs={}
        for n in (4,6):
            slots=set(p[:n]);signs[n]=sign(p[:n])*(-1)**sum(earlier[i] for i in range(9) if (i in vs)!=(i in slots))
        for g,c in words:
            f=[0]*9
            if len(g)==15:
                for j in range(6):f[p[j]]=1+p[g[j]]
                for j in range(3):f[p[6+j]]=tr[p[g[6+3*j]],p[g[7+3*j]],p[g[8+3*j]]]
                val=at(f)*signs[6]
            else:
                f[p[0]]=1+p[g[0]];f[p[3]]=1+p[g[1]]
                for j in range(4):f[p[5+j]]=tr[p[g[2+3*j]],p[g[3+3*j]],p[g[4+3*j]]]
                if any(not drefs[i][abs(f[i])-1][1] for i in [p[0],p[3],*p[5:]]):continue
                val=0
                for z,(i,j) in enumerate(P):
                    f[p[4]]=99+z
                    if not drefs[p[4]][98+z][1]:continue
                    f[p[1]]=94+i;f[p[2]]=94+j;val+=at(f)
                    f[p[1]]=94+j;f[p[2]]=94+i;val-=at(f)
                val*=signs[4]
            ans+=c*val
    fac=prod(factorial(gr.count(u)) for u in set(gr))*prod(v[1] for v in data)
    return F(ans,int(d["den"])*den**((43+b)//2))*fac*((-1)**((b-1)//2) if physical else 1)
