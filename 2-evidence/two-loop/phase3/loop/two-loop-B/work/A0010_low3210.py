"""Closed four-dimensional six-wave formula for the metric four-hole
component of h0,h1. Extract the low-first graviton term of the 3210 read
with an independent, non-collinear positive-helicity soft reference.
"""
from A0010_six28 import *
import A0010_rect as R
from collections import Counter
from itertools import permutations
def signword(w):return (-1)**sum(a>b for i,a in enumerate(w) for b in w[i+1:])
edges=list(combinations(range(6),2))
def chord(i,j):
    if i==j:raise ValueError('zero bracket')
    return (1,edges.index((i,j))) if i<j else (-1,edges.index((j,i)))
def Cword(seq,square):
    if len(set(seq))<4:raise ValueError('zero C')
    w=tuple(seq)+tuple(i for i in range(6) if i not in seq);m=signword(w);z=[]
    for i,j in (w[:2],w[2:4],w[4:]):
        s,h=chord(i,j);m*=s;z.append(h+15*square)
    return m,z
@cache
def polys():
    cc=fullcoeff();sec=V.J.tables()[2];out=[Counter(),Counter()]
    for (c,d,_),(_,tab) in zip(cc,sec):
        if not (c[1] or c[2]):continue
        kind=tuple(k for k,q in tab)
        if kind.count('C') not in (2,4):continue
        for perm in permutations(range(6)):
            for one in (range(4) if d==4 else (-1,)):
                v=-1;ids=[]
                for j,(k,w) in enumerate(tab):
                    u=tuple(perm[i] for i in w)
                    if k=='s':
                        _,h=chord(*u);v=-v;ids.extend((h,15+h))
                    elif k=='C':
                        m,g=Cword(u,j==one);v*=m;ids.extend(g)
                    else:raise ValueError(k)
                assert len(ids)==12
                key=tuple(sorted(ids))
                for o,p in zip(out,c[1:3]):o[key]+=v*p
    return [{k:int(v) for k,v in o.items() if v} for o in out]
def br(p,q):return p[0]*q[1]-p[1]*q[0]
def scalar(l,t):
    zz=[br(x[i],x[j]) for x in (l,t) for i,j in edges]
    common={}
    def mon(m):
        if m not in common:
            if not m:common[m]=1
            else:common[m]=mon(m[1:])*zz[m[0]]
        return common[m]
    return [sum(n*mon(k) for k,n in o.items())*F(1,10) for o in polys()]
def angular(l,t):return 168*br(t[0],t[1])**6*sum(br(l[2],l[k]) for k in (3,4,5))**2
def case(xi,right,ref):
    R.D=(2,1,2);tau=R.variable(1,0,0);x=R.variable(0,1,0);y=R.variable(0,0,1)
    b=(0,1);a=(1,0);ell=[(v,1) for v in xi]+[b];r=right[3];ss=[R.const(0),x,y,tau]
    l=[tuple(a[d]-sum(v*q[i]*n[d] for v,q,n in zip(ss,right,ell)) for d in range(2)) for i in (0,1)]+[a]+ell[:3]
    t=[(1,0),(0,1),(-1,-1)]+[tuple(v*w for w in q) for v,q in zip(ss[:3],right)]
    out=[R.const(0),R.const(0)]
    for i in range(6):
        if i==ref:continue
        den=br(l[ref],l[i]);g=br(l[ref],b);e=br(b,l[i]);assert R.h(e) and R.h(den) and R.h(g)
        ts=t.copy()
        for k,c in ((i,g),(ref,e)):ts[k]=tuple(v+tau*w*c/den for v,w in zip(t[k],r))
        assert all(not sum(p[m]*q[n] for p,q in zip(l,ts)) for m in range(2) for n in range(2))
        pre=R.const(br(r,t[i]))*den**2/(e*g**2)*angular(l,ts)
        if not pre:continue
        for o,v in enumerate(scalar(l,ts)):out[o]+=pre*v
    return [str(v.v[-1]) for v in out]
def main():
    controls();checks=[]
    for sd in (137,142):
        l,t=M.m.frame(6,sd);o=calc(l,t,(3,4))
        n=br(t[0],t[1])**6*br(l[2],l[5])**2;sim=scalar(l,t)
        assert [v*n for v in sim]==o[1:3],(sd,sim,o[1:3])
        checks.append(list(map(str,sim)))
    fix=[]
    for xi,r in [([2,-1,3],[(2,-3),(3,1),(-1,2),(1,3)]),([1,3,-2],[(1,2),(4,-1),(2,3),(-1,3)])]:
        z=case(xi,r,3);b=case(xi,r,4);assert z==b,(z,b)
        fix.append(dict(xi=xi,right=r,low_first=z,references=[3,4]))
    return dict(metric_formula_monomials=list(map(len,polys())),generic_frame_checks=checks,low_terms=fix)
if __name__=='__main__':print(json.dumps(main(),indent=2))
