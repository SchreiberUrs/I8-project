"""Exact conserved shell and longitudinal soft-graviton Ward matrices in a split Witt frame."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from random import Random
import json

HERE=Path(__file__).resolve().parent
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def mass(p):
    return 2*dot(p[:5],p[5:])
def pairing(p,q):
    return dot(p[:5],q[5:])+dot(p[5:],q[:5])
def total(vs):
    return list(map(sum,zip(*vs)))
def rank_minor(rows):
    a=[list(map(Q,row)) for row in rows]
    order=list(range(len(a)));piv=[];det=Q(1)
    for col in range(len(a[0])):
        i=len(piv)
        s=next((s for s in range(i,len(a)) if a[s][col]),None)
        if s is None:continue
        a[i],a[s]=a[s],a[i];order[i],order[s]=order[s],order[i]
        c=a[i][col];det*=c;a[i]=[v/c for v in a[i]]
        for j in range(i+1,len(a)):
            c=a[j][col]
            if c:a[j]=[s-c*t for s,t in zip(a[j],a[i])]
        piv.append(col)
    return dict(rows=order[:len(piv)],cols=piv,det=str(det))
def receipt(m):
    rng=Random(73619+m)
    while True:
        h=[[rng.randrange(-3,4) for _ in range(5)] for i in range(m-1)]
        h.append([-x for x in total(h)])
        v=[[0]*5 for _ in h]
        for i,j in combinations(range(m),2):
            for a,b,c in combinations(range(5),3):
                z=rng.randint(-2,2)
                for u,f,g in ((a,b,c),(b,c,a),(c,a,b)):
                    n=z*(h[i][f]*h[j][g]-h[i][g]*h[j][f])
                    v[i][u]+=n;v[j][u]-=n
        p=[x+y for x,y in zip(h,v)]
        if any(mass(t) for t in p) or any(total(p)):raise AssertionError
        cut=[mass(total(c)) for j in range(2,m-1) for c in combinations(p,j)]
        if 0 not in cut and len(rank_minor(p)["cols"])==m-1:break
    directions=[];ward=[]
    while len(directions)<2:
        u=[rng.randint(-4,4) for _ in range(5)]
        if any(dot(u,k)==0 for k in h) or (directions and len(rank_minor([directions[0]['dual'],u])['cols'])<2):continue
        i,j=next((i,j) for i,j in combinations(range(5),2) if h[0][i]*h[1][j]!=h[0][j]*h[1][i])
        den=h[0][i]*h[1][j]-h[0][j]*h[1][i]
        b0=[Q(0)]*5
        b0[i]=Q(h[0][j]*dot(u,h[1]),den);b0[j]=-Q(h[0][i]*dot(u,h[1]),den)
        b1=[-x-y for x,y in zip(u,b0)]
        assert dot(b0,h[0])==dot(b1,h[1])==0
        # Ten-dimensional slice; the extra anisotropic-axis tester is identically zero.
        dual=[0]*5+u
        axes=[[int(i==j) for i in range(10)] for j in range(10)]
        axis=next(j for j,x in enumerate(u) if x)
        for j in range(10):
            if j==axis:continue
            x=[u[axis]*a-pairing(dual,axes[j])*b for a,b in zip(axes[j],axes[axis])]
            assert pairing(dual,x)==0
            row=[]
            for t in p:
                term=Q(2*pairing(dual,t)*pairing(x,t),2*pairing(dual,t))
                row.append(int(term))
            assert sum(row)==0
            ward.append(row)
        directions.append(dict(dual=u,hard_dual_recoil=[list(map(str,b0)),list(map(str,b1))]))
    minor=rank_minor(ward);assert len(minor["cols"])==m-1
    return dict(m=m,hard=p,hard_minor=rank_minor(p),nonzero_labelled_proper_masses=len(cut),
                directions=directions,ward=ward,ward_minor=minor)
if __name__=="__main__":
    data=[receipt(n) for n in (5,7,9)]
    (HERE/"soft-root.json").write_text(json.dumps(data,indent=2))
    print([(d["m"],d["ward_minor"]) for d in data])

