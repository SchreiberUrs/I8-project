"""Transpose the full real chiral 3210 row onto the factorized middle-
Cayley four-by-five residue. Identical flavours of each degree are
combined only after applying the real bottom projectors."""
from A0010_3210_primitive import geometry,plus,scale,symbolic,masks
from A0010_3210_row import sgn,limits
from A0010_3210_transpose import H,controls
from A0010_3210_normal import realmaps
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from functools import cache
from math import lcm
from pathlib import Path
import numpy as np,json
TOP=(1<<24)-1
TYPES=[[w for w in range(16) if w.bit_count()==b] for b in (2,3)]
def basecode(m):
    d=m.bit_count()-2
    return 5**(TYPES[d].index(m)+(6 if d else 0))
def reorder(masks):
    return (-1)**sum((q>>(g+1)).bit_count() for h,q in enumerate(masks) for r in masks[h+1:] for g in range(8) if r>>g&1)
def seeddata(seed):
    hms=[(seed>>(8*j))&255 for j in range(3)]
    fms=[sum((m>>f&1)<<(j+1) for j,m in enumerate(hms)) for f in range(8)]
    return hms,fms,reorder(hms)
@cache
def choices(m,allm=False):
    z=[] if allm else [(m,1,0)]
    for j in range(1,4):
        if m>>j&1:z.append((m^(1<<j)^1,(-1)**((m% (1<<j)).bit_count()),j))
    return np.array(z,np.int64).T
def grouped(tot,key,value,select):
    ks=key[select];v=np.broadcast_to(value,key.shape)[select]
    if not len(ks):return
    order=np.argsort(ks);un,ix=np.unique(ks[order],return_index=True)
    for k,c in zip(un,np.add.reduceat(v[order],ix)):tot[int(k)]+=int(c)
def source():
    _,phi=geometry();xs=symbolic(phi);dual=plus(scale(xs[2],2),scale(xs[5],3))
    psi=[Counter() for j in range(3)];bot=Counter();low=Counter()
    for holes,co in dual.items():
        seed=TOP^holes;hms,ms,sg=seeddata(seed);sg*=co*sgn(holes,seed);d0=[8-v.bit_count() for v in hms]
        I=sum(1<<f for f,m in enumerate(ms) if m.bit_count()==3)
        allowed=I in phi and all(m.bit_count() in (2,3) for m in ms)
        if allowed:low[sum(basecode(m) for m in ms)]+=sg*840*(6*phi[I])
        for top in (False,True):
            if not top and not allowed:continue
            key=0;sign=sg;ns=[0]*3
            for f,m in enumerate(ms):
                vals=choices(m,top);sh=[1]*8;sh[f]=len(vals.T)
                occ,s,j=vals;sign=sign*s.reshape(sh)
                if top:
                    words=sum(((occ>>(e+1))&1)<<(8*e+f) for e in range(3))
                else:words=np.array([basecode(int(o)) for o in occ])
                key=key+words.reshape(sh);ns=[n+(j==g+1).reshape(sh) for g,n in enumerate(ns)]
            ds=[d+v for d,v in zip(d0,ns)]
            if top:
                sel=(ds[0]==2)&(ds[1]==4)&(ds[2]==6);grouped(bot,key,-840*sign,sel)
            else:
                n=sum(ns)
                for j in range(3):
                    sel=(ds[j]==limits[j]+1)&(ns[j]>0)
                    for g in range(3):
                        if g!=j:sel=sel&(ds[g]<=limits[g])
                    grouped(psi[j],key,-sign*H[n]*ns[j]*(6*phi[I]),sel)
    hs=[masks(d) for d in (6,4,2)];idx=[{m:i for i,m in enumerate(q)} for q in hs]
    B=np.zeros(tuple(map(len,hs)),np.int64)
    for k,v in bot.items():
        ms=[k>>(8*j)&255 for j in range(3)]
        B[tuple(i[m] for i,m in zip(idx,ms))]+=v*reorder([255,*ms])
    den=1;z=[];nums=[];original=B.copy()
    def pack(B):
        acc=Counter()
        for coord in zip(*np.nonzero(B)):
            m=[255]+[q[i] for q,i in zip(hs,coord)]
            words=[sum((g>>f&1)<<j for j,g in enumerate(m)) for f in range(8)]
            I=sum(1<<f for f,w in enumerate(words) if w.bit_count()==3)
            if I in phi and all(w.bit_count() in (2,3) for w in words):
                acc[sum(basecode(w) for w in words)]+=int(B[coord])*reorder(m)*6*phi[I]
        return acc
    for j,d in enumerate((6,4,2)):
        proj=realmaps(d,'physical');p=lcm(*(v.denominator for v in proj.flat))
        A=np.array([[int(v*p) for v in r] for r in proj],dtype=np.int64)
        next_=np.moveaxis(np.tensordot(A,B,axes=(1,j)),0,j)
        elected=p*B-next_;B=next_;den*=p
        z.append(pack(elected));nums.append(den)
    assert not np.any(B)
    old=pack(original)
    assert all(sum(Q(v.get(k,0),d) for v,d in zip(z,nums))==old.get(k,0) for k in set(old).union(*z))
    return {'low':[840,{str(k):v for k,v in low.items() if v}],**{'psi'+str(j+1):[840,{str(k):v for k,v in c.items() if v}] for j,c in enumerate(psi)},
            **{'grav'+str(j+1):[840*d,{str(k):v for k,v in c.items() if v}] for j,(c,d) in enumerate(zip(z,nums))}}
if __name__=='__main__':controls();print(json.dumps(source(),separators=(',',':')))

