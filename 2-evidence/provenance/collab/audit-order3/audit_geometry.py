"""Independent charge minors, generic cut inventory, and centered slope-space computation."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
from collections import Counter,defaultdict
import json
import sys

def rref(rows):
    a=[list(map(F,r)) for r in rows]
    piv=[];factor=1
    for c in range(len(a[0])):
        j=len(piv)
        k=next((k for k in range(j,len(a)) if a[k][c]),None)
        if k is None:continue
        if j!=k:a[k],a[j]=a[j],a[k];factor=-factor
        diag=a[j][c];factor*=diag
        a[j]=[v/diag for v in a[j]]
        for k in range(len(a)):
            if k!=j and a[k][c]:
                t=a[k][c];a[k]=[v-t*w for v,w in zip(a[k],a[j])]
        piv.append(c)
    return a,piv,factor

def pairing(blade,h,negative):
    # Interpret an ordered list as a blade in the exterior algebra of L*.
    value=0
    for j,axis in enumerate(negative):
        full=tuple(blade)+negative[:j]+negative[j+1:]
        if len(full)==len(set(full))==5:
            value+=h[axis]*(-1)**(j+sum(x>y for x,y in combinations(full,2)))
    return value

def hard(packet):
    soft=json.loads((packet/'d8-soft-read.json').read_text())
    total=0;dets=[]
    vol=tuple(range(5))
    for f in soft['families']:
        z=f['negative_volume_left_inverse'];M=[]
        for leg,b in z['rows']:
            h=f['hard'][leg-1]; assert leg<=4 
            M.append([(-1)**i*pairing(b,h,vol[:i]+vol[i+1:]) for i in range(5)]+[pairing(b,h,vol)])
        assert M==z['matrix']
        _,piv,det=rref(M);assert len(piv)==6
        dets.append(int(det))
        for v in f['vector_tests']:
            r,x=map(tuple,(v['r'],v['x']))
            chi={str(31^(1<<i)):(-1)**i*r[i] for i in range(5) if r[i]}
            assert chi==v['spin_coefficients'] and not sum(a*b for a,b in zip(r,x))
            total+=1
    print('hard-only Clifford determinants',dets,'bottom spinors matched',total)

def subtot(x,I):
    return [sum(x[j][k] for j in I) for k in range(5)]

def dot(x,y):return sum(t*u for t,u in zip(x,y))

def geometry(packet):
    data=json.loads((packet/'d9-ordinary-cut-coverage.json').read_text())
    g,=data['geometries'];h=g['center']
    cuts=[I for k in range(2,6) for I in combinations(range(10),k) if k<5 or 0 in I]
    assert cuts==list(map(tuple,data['cuts']))
    rows=[[int(i==j)*h[j][k] for j in range(10) for k in range(5)] for i in range(10)]
    rows += [[int(k==a) for j in range(10) for k in range(5)] for a in range(5)]
    a,piv,_=rref(rows);free=[j for j in range(50) if j not in piv]
    cls=defaultdict(list);counts=Counter()
    near=[[x+y for x,y in zip(h0,dh)] for h0,dh in zip(h,g['hard_velocity'])]
    ratios=set()
    for I in cuts:
        s=subtot(h,I);assert any(s)
        raw=[int(j in I)*s[k] for j in range(10) for k in range(5)]
        c=[raw[f]-sum(raw[p]*r[f] for r,p in zip(a,piv)) for f in free]
        n=next((v for v in c if v),1);cls[tuple(v/n for v in c)].append(I)
        v=subtot(near,I);aa,bb=[dot(v,subtot(g[k],I)) for k in ('at_one_dual_a','at_one_dual_b')]
        assert bb;ratios.add(F(aa,bb))
        for order in range(4):
            k=len(I)+1; m=12-k
            if k%2==0: typ='even'
            else:
                ex1=3*(order-(k-3)//2);ex2=3*(3-order-(m-3)//2)
                assert ex1+ex2==0
                typ='negative' if min(ex1,ex2)<0 else ('classical' if k==3 else 'seed')
            counts[typ]+=1
    zero=cls.pop((0,)*len(free))
    print('center tangent dimension',len(free),'zero cuts',zero,'distinct nonzero hyperplanes',len(cls))
    print('coincident classes',[v for v in cls.values() if len(v)>1])
    print('distinct nearby ratios',len(ratios),'orders',dict(counts))
    assert len(free)==35 and zero==[(0,1),(2,3)] and len(cls)==494 and len(ratios)==501
    assert counts==dict(even=984,negative=765,classical=45,seed=210)

if __name__=='__main__':
    hard(Path(sys.argv[1]));geometry(Path(sys.argv[2]))

