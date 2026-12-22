"""Rational on-shell lifts and hard-plane complements for B's formal Taylor frames.
This certificate concerns the orbital and auxiliary coordinates of each frame."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations,permutations
from hashlib import sha256
import numpy as np
import json
W=Path(__file__).resolve().parent
B=W.parents[1]/'two-loop-B/work'
def parse(name):return json.loads((B/name).read_bytes())
def frames():
    q='B6-one-origin-higher.json'
    for a in parse(q)['additional']:yield ('one',q,a['seed'],3,2,None)
    q='B6-higher-3111-determining.json'
    for seed in parse(q)['seeds']:
        for x in ((1,1,0),(1,0,0),(0,1,0)):
            yield ('3111',q,seed,3,2,(x,(0,0,1)))
    for sh,m in [('883',1),('8821',2)]:
        q=f'B6-two-origin-higher-{sh}.json'
        for a in parse(q)['additional']:yield (sh,q,a['seed'],2,m,None)
        q=f'B6-higher-3321-localizer-{sh}.json'
        for a in parse(q)['additional']:
            for aux in ([((1,k),) for k in (0,1,-1,2)] if m==1 else [((1,0),(0,1))]):
                yield (sh+'-3321',q,a['seed'],2,m,aux)
    q='B6-higher-last.json'
    for a in parse(q)['two_origin_high_slot']:yield ('883-high',q,a['seed'],2,1,((1,0),))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def parity(p):return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def minor(a,ix):
    return sum(parity(p)*np.prod([int(row[ix[j]]) for row,j in zip(a,p)],dtype=object) for p in permutations(range(len(a))))
def check(s):
    family,file,seed,n,m,aux=s
    rng=np.random.default_rng((130023 if n==3 else 220319)+seed)
    rays=[list(map(int,rng.integers(-3,4,n))) for _ in range(2)]
    y=[list(map(int,rng.integers(-3,4,n))) for _ in range(m)] if aux is None else aux
    balanced=lambda r:[-sum(r)]*3+[3*i for i in r]
    V=list(map(balanced,rays));Y=list(map(balanced,y))
    P=[[3,0,-3]+[0]*n,[0,3,-3]+[0]*n]
    assert all(sum(r)==0 for r in [*P,*V,*Y]) and all(dot(a,b)==0 for a in P for b in Y)
    lifts=[]
    for i in range(n):
        x,y=V[0][3+i],V[1][3+i]
        c=[Q(-2*x+y,9),Q(x-2*y,9),Q(x+y,9)]
        assert sum(c)==0
        for k in range(2):
            assert dot(c,P[k])+V[k][3+i]==0 and dot(c,V[k])==0
        lifts.append(list(map(str,c)))
    count=0
    for t in (0,1,-1,2,-2):
        p=[[a+t*b for a,b in zip(u,v)] for u,v in zip(P,V)]
        for v,u in zip(p,P):
            mean=Q(sum(v[:3]),3);assert [a-mean for a in v[:3]]==u[:3]
        a,b,d=dot(p[0],p[0]),dot(*p),dot(p[1],p[1]);g=a*d-b*b
        assert g>0 and (t or g==243)
        ys=[]
        for h in Y:
            l,r=dot(h,p[0]),dot(h,p[1])
            A,D=d*l-b*r,a*r-b*l
            z=[g*u-A*x-D*y for u,x,y in zip(h,*p)]
            assert sum(z)==0 and all(dot(z,row)==0 for row in p)
            ys.append(z)
        for k in range(1,m+1):
            for ids in combinations(range(m),k):
                old=p+[Y[i] for i in ids];new=p+[ys[i] for i in ids]
                for ix in combinations(range(n+3),2+k):
                    assert minor(new,ix)==g**k*minor(old,ix);count+=1
    return dict(family=family,receipt=file,seed=seed,V=V,Y=Y,undotted_t_c_by_new_velocity=lifts,checked_minors=count)
def main():
    sr=list(frames());out=[check(s) for s in sr]
    names=set(s[1] for s in sr)|{'B6_higher_last.py','B6_higher_localizer.py','B6_higher_3111_complete.py','B6_one_origin_higher.py','B6_two_origin_higher.py'}
    return dict(frames=out,total=len(out),minor_evaluations=sum(a['checked_minors'] for a in out),
                sha256={str(p.name):sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),*[B/s for s in sorted(names)]]})
if __name__=='__main__':print(json.dumps(main(),indent=1))
