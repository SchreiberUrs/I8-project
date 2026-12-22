"""Independent characteristic-three exterior-incidence rank with conservation and null tangents.
A row is represented by disjoint masks for +1 and -1. All reductions certify rational rank lower bounds.
"""
from itertools import combinations
from math import comb
from hashlib import sha256
from pathlib import Path
from random import Random
from time import monotonic
import json
from B9_pair_symbols import P2,P3,PAIRS,TRIP

def vec(n,entries):
    y=[0]*n
    for k,v in entries:y[k]=(y[k]+v)%3
    return y
def dot(a,b):return sum(x*y for x,y in zip(a,b))%3
def pivadd(piv,x):
    a=[v%3 for v in x]
    for j in range(len(a)-1,-1,-1):
        t=a[j]
        if not t:continue
        if j not in piv:
            piv[j]=[(t*x)%3 for x in a]
            return True
        a=[(x-t*y)%3 for x,y in zip(a,piv[j])]
    return False
def null(rows,n):
    pivot={}
    for row in rows:pivadd(pivot,row)
    out=[]
    for j in range(n):
        if j in pivot:continue
        x=vec(n,[(j,1)])
        for i in sorted(pivot):x[i]=(-dot(pivot[i],x))%3
        assert all(not dot(y,x) for y in rows)
        out.append(x)
    return out
def plus(x,y):return [(a+b)%3 for a,b in zip(x,y)]
def generic(seed):
    g=Random(seed);eye=[vec(4,[(i,1)]) for i in range(4)]
    while True:
        hh=eye+[[g.randrange(-3,4) for a in range(4)] for i in range(5)]
        hh.append([-sum(a) for a in zip(*hh)])
        classes=set()
        for r in hh:
            unit=next((z%3 for z in r if z%3),0)
            if not unit:break
            classes.add(tuple((z*unit)%3 for z in r))
        if len(classes)!=10:continue
        quad=[[a[i]*a[j]%3 for i in range(4) for j in range(i,4)] for a in hh]
        if not null(quad,10):return hh
def frames(h):
    n=len(h)
    cb=null([list(row) for row in zip(*h)]+[vec(n,[(9,1)])],n)
    eq=[vec(40,[(4*i+j,a) for j,a in enumerate(v)]) for i,v in enumerate(h)]
    eq += [vec(40,[(4*i+j,1) for i in range(n)]) for j in range(4)]
    eq += [vec(40,[(4*i+j,1)]) for i in range(4) for j in range(i)]
    vb=null(eq,40);assert len(vb)==20 and len(cb)==5
    edges={}
    for i,j in combinations(range(n),2):
        eq=vec(40,[(4*i+t,h[j][t]) for t in range(4)]+[(4*j+t,h[i][t]) for t in range(4)])
        edges[i,j]=[dot(z,eq) for z in vb]
    return cb,edges
def ext(a,b,c):
    ab=[(a[i]*b[j]-a[j]*b[i])%3 for i,j in PAIRS]
    plus=minus=0
    for ix,(i,j,k) in enumerate(TRIP):
        z=(ab[P2[i,j]]*c[k]-ab[P2[i,k]]*c[j]+ab[P2[j,k]]*c[i])%3
        if z==1:plus|=1<<ix
        if z==2:minus|=1<<ix
    return plus,minus
def extrow(coeff,x):
    p=m=0
    for i,v in enumerate(coeff):
        if not v:continue
        a,b=x if v==1 else (x[1],x[0])
        p|=a<<(1140*i);m|=b<<(1140*i)
    return p,m

def addrow(piv,row):
    p,m=row
    while p or m:
        top=max(p.bit_length(),m.bit_length())-1
        unit=p.bit_length()==top+1
        if top not in piv:
            if not unit:p,m=m,p
            piv[top]=(p,m,~(p|m))
            return True
        a,b,az=piv[top]
        if unit:a,b=b,a
        z=~(p|m)
        p,m=(p&az)|(a&z)|(m&b),(m&az)|(b&z)|(p&a)
    return False

def run(seed):
    h=generic(seed);cb,edges=frames(h);total={};hist=[];picked=[]
    t=monotonic()
    for (i,j),mass in edges.items():
        same=[(z[i]-z[j])%3 for z in cb];cc=null([same],5)
        assert len(cc)==4
        extlegs=[k for k in range(10) if k not in (i,j)]
        pull=[edges[a,b] for a,b in combinations(extlegs,2)]+[plus(edges[min(i,a),max(i,a)],edges[min(j,a),max(j,a)]) for a in extlegs]
        selected=[];piv={}
        assert pivadd(piv,mass)
        for p in pull:
            if pivadd(piv,p):selected.append(p)
        assert len(selected)==17
        triples=[ext(mass,v,w) for v,w in combinations(selected,2)]
        for s,z in enumerate(cc):
            for k,v in enumerate(triples):
                if addrow(total,extrow(z,v)):picked.append([i,j,s,k])
        hist.append([i,j,len(total)])
        print(i,j,len(total),round(monotonic()-t,1),flush=True)
        if len(total)==5700:break
    return dict(field=3,h=h,rank=len(total),upper_bound=5700,hist=hist,
        pivots_digest=sha256(json.dumps(picked,separators=(',',':')).encode()).hexdigest())

def main():
    row=run(83)
    f=Path(__file__).resolve().with_name('B9-pair-odd.json')
    f.write_text(json.dumps(dict(check=row,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),Path(__file__).with_name('B9_pair_symbols.py'))}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
