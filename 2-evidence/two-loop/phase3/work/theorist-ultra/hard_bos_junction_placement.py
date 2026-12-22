"""Four bosonic action cubics at either the central rigid source or its spin-ghost path term."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from math import lcm
import sys
import hard_junctions as hj
bm,hp,fc,ct,cs,r,B,s=hj.bm,hj.hp,hj.fc,hj.ct,hj.cs,hj.r,hj.B,hj.s
axes=hj.axes

@lru_cache(maxsize=None)
def central(hi,j):
    v,k=divmod(j,32);L,D=hp.bil(31,k);H=fc.tensor(hi)
    L=fc.action(H,L) # on a vector, the exterior action is just H
    metric=tuple((B.sym(v,i.bit_length()-1),a*(1+int(v==i.bit_length()-1))) for i,a in L.items())
    form=tuple((m,-c) for m,c in ct.exterior(fc.action(H,D),{1<<v:1}).items())
    return metric,form

@lru_cache(maxsize=None)
def chain(m,j):return hj.susyh(m,j),hj.met.susy(j,m)

def integers(rows):
    den=lcm(*(row[-1].denominator for row in rows))
    return [(*row[:-1],int(den*row[-1])) for row in rows],den

@lru_cache(maxsize=65536)
def ccc(h,c,g):
    T=tuple((a,b,v*t) for k,t in h for a,b,v in fc.tensor(k))
    x=fc.fluxvar({g:1},T)
    y=hj.red.dw.dualform(ct.exterior(dict(c),{g:1}))
    return tuple(s.add((1,x),(-2,y)).items())

def do_cc(A,da,single,ds,ms,Y,sy):
    U=defaultdict(int)
    for j,g,w in single:
        for m in ms:
            h,c=Y(m,j)
            for f,a in ccc(h,c,g):U[m,f]+=w*a
    ans=0
    for (m,f),w in U.items():
        if w:
            for ax in axes:
                for src,sc in B.interior(ax,B.items(f)):ans+=w*sc*A.get((src,(ax,)),{}).get(m,0)
    return Q(ans,2*sy*ds*da)

def do_hc(A,da,single,ds,twice,dt,ms,Y,sy):
    def part(rows,d,tag):
        x=0
        for j,ax,g,w in rows:
            for m in ms:
                _,c=Y(m,j)
                if c:
                    for k,a in hj.met.grav(g,ax,c):x+=w*a*A.get((k,(ax,) if tag else ()),{}).get(m,0)
        return Q(x,6*sy*d*da)
    return part(((j,ax,g,w) for j,g,w in single for ax in axes),ds,True)+part(twice,dt,False)

def do_ch(A,da,H,db,ms,Y,sy):
    W=defaultdict(int)
    for (src,key),row in H.items():
        if len(key)>1:continue
        for j,c in row.items():
            for m in ms:
                _,y=Y(m,j)
                if y:
                    for ax in key or axes:
                        for f,b in hj.moved_c(src,ax,y):W[m,-1 if key else ax,f]+=c*b
    num=0
    for (m,tag,f),w in W.items():
        if w:
            for ax in axes:
                for k,c in B.interior(ax,B.items(f)):
                    key=(ax,) if tag==-1 else tuple(sorted((ax,tag)))
                    num+=w*c*A.get((k,key),{}).get(m,0)
    return Q(num,2*sy*da*db)

def do_hh(A,da,H,db,ms,Y,sy):
    AH=hj.metric(A);YB=defaultdict(lambda:defaultdict(int))
    for (b,key),row in H.items():
        for j,c in row.items():
            for m in ms:
                h,_=Y(m,j)
                for v,k in h:YB[b,v,key][m]+=c*k
    num=0
    for (a,b,v,l,rr),c in hj.ehkernel().items():
        x=AH.get((a,l));y=YB.get((b,v,rr))
        if x and y:num+=c*sum(k*y.get(m,0) for m,k in x.items())
    return Q(num,8*sy*9*da*db)

def main():
    path="--path" in sys.argv
    name,script=("hard-first-rigid-moments.json","hard_rigid_moments.py") if path else ("hard-first-ordinary-bos-metric.json","hard_ordinary_bos_moments.py")
    A,da=hj.moments(name,script);X,db=hj.moments("hard-first-mixed-metric.json","hard_mixed_metric_moments.py");H=hj.metric(X);db*=9
    a,b=hj.met.inputs();sa,ds=integers(a);sb,dt=integers(b)
    Y,sy=(chain,4) if path else (central,8)
    ms=sorted({m for z in A.values() for m in z})
    v=[do_cc(A,da,sa,ds,ms,Y,sy),do_hc(A,da,sa,ds,sb,dt,ms,Y,sy),do_ch(A,da,H,db,ms,Y,sy),do_hh(A,da,H,db,ms,Y,sy)]
    print("path" if path else "central","left indices",len(ms),"CC,HC,CH,HH",*v,"sum",sum(v),flush=True)
    if path:assert sum(v)==-Q(191158237519,14221644595200)
if __name__=="__main__":main()
