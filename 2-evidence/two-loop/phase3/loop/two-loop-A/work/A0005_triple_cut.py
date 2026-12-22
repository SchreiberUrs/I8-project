"""D-dimensional three-particle four-point cut in two four-plane spinor frames.
Only a five-plane is required. The two component trees share the three-cut plane."""
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict
from functools import cache
from math import prod
from hashlib import sha256
from pathlib import Path
import json

def det(a,b): return a[0]*b[1]-a[1]*b[0]
def mat(p): return tuple(x*y for x in p[0] for y in p[1])
def add(v,w): return tuple(a+b for a,b in zip(v,w))
def invdet(p,q):
    return p[0]*q[3]+q[0]*p[3]-p[1]*q[2]-p[2]*q[1]

def pair(S,x,y,sign):
    # S is a symmetric 2x2 matrix. Its signed rank-one summands are the two legs.
    A=(1,x);B=(1,y)
    return ((A,tuple(F(sign*(y*S[j]-S[2+j]),y-x) for j in (0,1))),
            (B,tuple(F(sign*(S[2+j]-x*S[j]),y-x) for j in (0,1))))

def trees(legs):
    for lone in legs:
        rest=sorted(set(legs)-{lone})
        for j in rest[1:]:
            yield (lone,(rest[0],j),tuple(x for x in rest[1:] if x!=j))

@cache
def topology(L,R):
    # Each tree has a central node and two cherries. Glue the three cut leaves.
    ends=defaultdict(list)
    adj=[[] for i in range(6)]
    for n,tree in ((0,L),(3,R)):
        ends[tree[0]].append(n)
        for i,ch in enumerate(tree[1:],n+1):
            adj[n].append(i);adj[i].append(n)
            for label in ch: ends[label].append(i)
    for label in range(4,7):
        u,v=ends[label]
        adj[u].append(v);adj[v].append(u)
    ex={ends[i][0]:i for i in range(4)}
    if len(ex)!=4:
        return ()
    core=[n for n in range(6) if n not in ex]
    paths=[]
    for first in adj[core[0]]:
        prev,cur=core[0],first
        path=[]
        while cur not in core:
            if cur in path:
                return ()
            path.append(cur)
            nei=adj[cur][:]
            nei.remove(prev)
            prev,cur=cur,nei[0]
        if cur!=core[1]:
            return ()
        paths.append(tuple(ex[i] for i in path))
    if sorted(map(len,paths)) not in ([0,2,2],[1,1,2]):
        return ()
    return next(v for v in paths if len(v)==2)

LTS=list(trees((0,1,4,5,6)))
RTS=list(trees((2,3,4,5,6)))

def cutdata(a,b,x,y,z,w):
    rr=[(1,0),(0,1),(a,b)]
    ints=[(v,v) for v in rr]
    S=tuple(map(sum,zip(*(mat(v) for v in ints))))
    ab=pair(S,x,y,1); cd=pair(S,z,w,-1)
    def eval5(pair,side):
        aa,bb=pair
        # Normalized scalar trees with the common internal Grassmann minors removed.
        f=[]
        for pos in (0,1):
            fac=[det(r,aa[pos])*det(r,bb[pos]) for r in rr]
            f.append(det(aa[pos],bb[pos])**2*F(sum(fac),prod(fac)))
        legs={i:k for i,k in zip((0,1) if side==1 else (2,3),pair)}
        legs.update({i+4:(v,tuple(-side*h for h in v)) for i,v in enumerate(rr)})
        def m2(ch):
            p,q=(legs[i] for i in ch)
            return det(p[0],q[0])*det(p[1],q[1])
        return f,[(t,F(1,m2(t[1])*m2(t[2]))) for t in (LTS if side==1 else RTS)]
    lm,ls=eval5(ab,1);rm,rs=eval5(cd,-1)
    ex=list(map(mat,ab+cd))
    return lm,rm,ls,rs,ex

def compare(params,angle):
    lm,rm,ls,rs,ex=cutdata(*params)
    # Rotation on the exceptional two-oscillator block. Other two cut lines
    # carry one oscillator of the pair. Four independent flavor pairs.
    tree=(lm[0]*rm[1]+lm[1]*rm[0])*((1+angle)/2)**2 + (
          lm[0]*rm[0]+lm[1]*rm[1])*((1-angle)/2)**2
    box=F(0);N=0
    for (lt,ld),(rt,rd) in product(ls,rs):
        ch=topology(lt,rt)
        if not ch: continue
        i,j=ch
        v=invdet(ex[i],ex[j])
        if (i<2)!=(j<2):
            v+=F(1,2)*(ex[i][1]-ex[i][2])*(ex[j][1]-ex[j][2])*(angle-1)
        box+=ld*rd*v*v
        N+=1
    return tree,box,N

def main():
    samples=[]
    for params in [(2,3,1,-2,4,-1),(1,3,5,-1,2,-4),(3,4,2,7,-3,5),
                   (-2,5,1,4,-3,7),(5,-3,2,3,5,9)]:
        for angle in map(F,[-1,0,1,F(3,5),F(-5,13)]):
            u,v,n=compare(params,angle)
            assert u==v,(params,angle,u,v, u/v if v else None)
            samples.append([params,str(angle),str(u)])
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
         tree_pairs=225,surviving_labelled_products=n,rational_cuts=samples),indent=2))
if __name__=='__main__':
    main()
