"""Reduced one-flux and fused-pair operators for the rigid spin-CS sector on A12."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from time import monotonic
import sys
import double_flux_ward as dw
fc,bm,raw,r,s,B,ct=dw.fc,dw.bm,dw.raw,dw.r,dw.s,dw.B,dw.ct
pos,cs,hp=fc.pos,fc.cs,fc.hp

@lru_cache(maxsize=None)
def first(F,ax,src):
    A={1<<ax:1}
    if src<0:
        S=fc.fluxvar(dict(F),fc.tensor(src))
        val=s.add((1,ct.gamma(ct.ins(ax,S),bm.ep)),(1,ct.gamma(A,ct.gamma(S,bm.ep))))
    else:
        form=ct.exterior(A,{src:1})
        star=dw.dualform(ct.exterior(dict(F),form))
        val=s.add((2,ct.gamma(star,bm.ep)),(2*dw.gm.ip(dict(F),form),bm.ep))
    return tuple(val.items())

@lru_cache(maxsize=None)
def second(F,G,ax,src):
    # W wedge n wedge i_L C. The normal slope and its top spin are already extracted.
    if src<0:return ()
    W=ct.exterior(dict(F),dict(G))
    z=ct.exterior(ct.exterior(W,{1<<10:1}),ct.ins(ax,{src:1}))
    a=-z.get(B.full,0)
    return ((31,a),) if a else ()

def dual_first(z,y,P,F,d):
    L,R=P[d:d+2]
    z0={};z1={}
    for j in z.keys()|y.keys():
        p=L if j<0 else R
        col=lambda a,j:first(F,a,j)
        if j in z:
            z0=s.add((1,z0),(1,raw.lin({j:z[j]},p,col)))
            z1=s.add((1,z1),(1,raw.lin({j:z[j]},bm.n,col)))
        if j in y:z1=s.add((1,z1),(1,raw.lin({j:y[j]},p,col)))
    return z0,z1

def one(h,fs,o,d,pair,reads,den):
    if d>=3 or 8 in o[:d]:return Q(0)
    if pair and (d or o[0]>o[1] or 8 not in o[:2]):return Q(0)
    sites=list(range(6))
    if pair:sites[1]=0
    den*= (2 if pair else 24)*12**d*6**(4-d-pair)*prod(fs[i][2] for i in o)
    ans=Q(0)
    for w,pts in hp.il.rule(2):
        val=0
        for p in pts:
            P=bm.route(h,o,p,sites)
            for src,axes in reads.items():
                if pair:
                    if not any(31 in z for z in axes.values()):continue
                    z,_=pos.incoming(P,fs,o,2,src)
                    y=raw.lin(z,P[0],lambda a,j:second(fs[o[0]][1],fs[o[1]][1],a,j)) ;z={}
                else:
                    z,y=pos.incoming(P,fs,o,d+1,src)
                    z,y=dual_first(z,y,P,fs[o[d]][1],d)
                    z,y=pos.prefix(P,fs,o,d,z,y)
                val+=cs.dot(axes.get(10,{}),z)
                for a,x in P[-1]:
                    if a in axes:val+=x*cs.dot(axes[a],y)
        ans+=w*val/(den*sum(pts[0])**5)
    return ans

EXPECTED=[
 (Q(33686220109,23702740992000)-Q(68142601,5267275776000)+Q(1420584401,1185137049600),-Q(84101,387072000)),
 (Q(3896018489,71108222976000)+Q(100152701,2539579392000),Q(0)),
 (Q(7470511,3555411148800)-Q(1426219,888852787200),Q(0))]

def main():
    h,fs=raw.prepare(0,0,0);reads,den,_=cs.sewn_mixed();start=monotonic();sums=[[Q(0),Q(0)] for _ in range(3)]
    full="--full" in sys.argv
    for i,o in enumerate(permutations(bm.labels) if full else [bm.labels]):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        for d,row in enumerate(sums):
            for j in range(2):row[j]+=one(h,fs,o,d,j,reads,den)
        if (i+1)%30==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    for d,z in enumerate(sums):print("prefix",d,"one, pair",*z,"sum",sum(z),flush=True)
    if full:assert list(map(tuple,sums))==EXPECTED,(sums,EXPECTED)
    print("total",sum(map(sum,sums)),flush=True)
if __name__=="__main__":main()
