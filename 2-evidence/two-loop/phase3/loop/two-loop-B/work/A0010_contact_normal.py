"""Test globally polynomial four-plane Ward contacts on the normal-dependent
part of the 3330 source comparison. Each sample has hard degree twenty,
seven identical bosonic on-shell superfields, and eight residual anti-chiral
variables. Exact Bose averaging before evaluation.
"""
from A0010_fiveplane import matrices,np
from A0010_trace import weight
from fractions import Fraction as F
from functools import cache
from itertools import combinations,permutations,product
from random import Random
from collections import Counter
import json
def br(a,b):return a[0]*b[1]-a[1]*b[0]
M,A,K=matrices();bias=dict(zip(M,map(int,np.diag(7*A[0]@(11*np.eye(56,dtype=int)-K)-18*np.eye(56,dtype=int)))))
# Seven labels, first 3 hard. Residual slots are low,high1,high2,high3.
a=(1,0);b=(0,1);right=[(1,0),(0,1),(-1,-1),(1,2),(0,0),(0,0),(0,0)]
left=[(1,-1),(1,-2),a,b,b,b,b]
subst=[(-1,0),(-2,0),(0,0),(1,0),(1,1),(1,2),(1,3)]
@cache
def triple(t):
    i,j,k=t;v=Counter()
    for u,x,y in ((i,j,k),(j,k,i),(k,i,j)):
        coeff,slot=subst[u];v[slot]+=coeff*br(left[x],left[y])
    nz=[(q,t) for q,t in sorted(v.items()) if t]
    if not nz:return 0,()
    assert len(nz)==2 and nz[0][1]==-nz[1][1]
    return nz[0][1],(nz[0][0],nz[1][0])
@cache
def evaluate(edges):
    reg=defect=top=0
    for options in product((0,1),repeat=8):
        w=(-1)**sum(options);js=[e[v] for e,v in zip(edges,options)];ds=tuple(js.count(j) for j in (1,2,3))
        if ds==(0,0,0):top+=w;reg+=w
        if max(ds)!=3 or ds.count(3)!=1:continue
        h=sum(ds);slot=1+ds.index(3);m=sum(1<<i for i,c in enumerate(js) if c==slot)
        coeff=-3*weight(h)*(-1)**h*w
        reg+=coeff;defect+=coeff*bias[m]
    assert reg==0,(edges,reg)
    return top,defect
def fixture(rng):
    pairs=list(combinations(range(7),2))
    while True:
        angle=[rng.choice(pairs) for _ in range(3)];sq=rng.choice(pairs)
        counts=[4-sum(j in p for p in angle)+int(j in sq) for j in range(7)]
        if min(counts)<0 or max(counts)>8:continue
        lines=[]
        for n in range(8):
            must=[j for j,c in enumerate(counts) if c==8-n]
            rest=[j for j,c in enumerate(counts) if c and j not in must]
            if len(must)>3 or len(rest)<3-len(must):break
            sel=tuple(sorted(must+rng.sample(rest,3-len(must))))
            for j in sel:counts[j]-=1
            lines.append(sel)
        if len(lines)==8:return lines,angle,sq
def one(fix):
    lines,angles,sq=fix;pack=Counter()
    for p in permutations(range(7)):
        w=br(right[p[sq[0]]],right[p[sq[1]]])
        if not w:continue
        for i,j in angles:w*=br(left[p[i]],left[p[j]])
        if not w:continue
        es=[]
        for lin in lines:
            c,e=triple(tuple(p[j] for j in lin));w*=c
            if not w:break
            es.append(e)
        if w:pack[tuple(es)]+=w
    top=delta=0
    for es,w in pack.items():
        if not w:continue
        t,z=evaluate(es);top+=w*t;delta+=w*z
    assert not top
    return F(delta,18),sum(bool(v) for v in pack.values())
def main():
    rng=Random(71927);seen=[]
    for i in range(120):
        fix=fixture(rng);v,n=one(fix)
        if n:seen.append([i,n,str(v)])
        if v:return dict(found=True,trial=i,contact=fix,nonzero_packed_terms=n,read=str(v),earlier=seen[:-1])
    return dict(found=False,searched=120,nonempty=seen)
if __name__=='__main__':print(json.dumps(main(),indent=2))
