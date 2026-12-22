"""A right metric coupled to the companion right form by the ordinary HCC action cubic."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
from math import lcm,prod
import json,sys
import hard_cs_reduced as red
pos,raw,cs,bm,r,B,s,ct,hp=red.pos,red.raw,red.cs,red.bm,red.r,red.B,red.s,red.ct,red.hp

@lru_cache(maxsize=40000)
def susy(j,m):
    v,k=divmod(j,32)
    return tuple((f,-c) for f,c in ct.exterior(hp.bil(m,k)[1],{1<<v:1}).items())

@lru_cache(maxsize=None)
def grav(g,ax,Y):
    # 24 times P J[-e_ax wedge delta C, g]. Y stores 4 delta C.
    z=defaultdict(int)
    for src,u in Y:
        for j,c in raw.bcol(((g,1),),ax,src):
            if j<0:z[j]+=u*c
    return tuple(r.clean(z).items())

def addrows(out,tag,rows):
    for j,ax,g,v in rows:
        if not v:continue
        for m in range(32):
            y=susy(j,m)
            if not y:continue
            for k,a in grav(g,ax,y):out[k,tag,m]+=a*v

def build(single,twice):
    out=defaultdict(Q)
    for ax in (0,1,2,3,4,10):
        addrows(out,ax,((j,ax,g,c) for j,g,c in single))
    addrows(out,-1,twice)
    out=r.clean(out);den=24*lcm(*(v.denominator for v in out.values()))
    rows=defaultdict(lambda:defaultdict(dict))
    for (j,ax,m),c in out.items():rows[j][ax][m]=int(c*(den//24))
    return rows,den

def inputs():
    a=(cs.HERE/"hard-first-marked.json").read_bytes()
    assert sha256(a).hexdigest()==cs.PIN
    b=json.loads((cs.HERE/"hard-first-twice-marked.json").read_text(encoding="utf-8"))
    assert b["orders"]==120 and b["labels"]==list(hp.D)
    assert b["script_sha256"]==sha256((cs.HERE/"hard_batched_mixed.py").read_bytes()).hexdigest()
    return [(j,g,Q(c)) for j,g,c in json.loads(a)["components"]],[(j,i,g,Q(c)) for j,i,g,c in b["components"]]

def one(h,fs,o,d,pair,reads,den):
    if d>=3 or 8 in o[:d] or (pair and (d or o[0]>o[1] or 8 not in o[:2])):return Q(0)
    sites=list(range(6))
    if pair:sites[1]=0
    den*=(2 if pair else 24)*12**d*6**(4-d-pair)*prod(fs[i][2] for i in o)
    ans=Q(0)
    for w,pts in hp.il.rule(2):
        val=0
        for p in pts:
            P=bm.route(h,o,p,sites)
            for src,axes in reads.items():
                if pair:
                    if not any(31 in v for v in axes.values()):continue
                    z,_=pos.incoming(P,fs,o,2,src)
                    y=raw.lin(z,P[0],lambda a,j:red.second(fs[o[0]][1],fs[o[1]][1],a,j));z={}
                else:
                    z,y=pos.incoming(P,fs,o,d+1,src)
                    z,y=red.dual_first(z,y,P,fs[o[d]][1],d)
                    z,y=pos.prefix(P,fs,o,d,z,y)
                val+=sum(p)*cs.dot(axes.get(-1,{}),y)+cs.dot(axes.get(10,{}),z)
                for a,x in P[-1]:
                    if a in axes:val+=x*cs.dot(axes[a],y)
        ans+=w*val/(den*sum(pts[0])**5)
    return ans

def check():
    dw=red.dw
    for j,g,m in ((60,464,7),(181,340,3),(177,464,30),(189,263,2),(40,15,31),(175,57,2),(111,771,4)):
        for ax in range(11):
            Y=dict(susy(j,m));G={g:1}
            F=ct.exterior({1<<ax:-1},Y)
            Z=dw.stress2(F,G)
            tr=red.fc.trace(Z)
            # Z = 2 J(F,G), trace reverse subtracts tr(Z)/9.
            out={B.sym(i,k):6*c for i,k,c in Z if i<=k}
            for i in range(11):
                k=r.dual(i)
                if i<=k:out[B.sym(i,k)]=out.get(B.sym(i,k),0)-Q(2,3)*tr
            assert dict(grav(g,ax,susy(j,m)))==r.clean(out)
    print("77 metric-port variations checked against the quadratic stress",flush=True)

def main():
    check()
    if "--check" in sys.argv:return
    single,twice=inputs();X,den=build(single,twice)
    print("metric sources",len(X),"moments",sum(len(v) for a in X.values() for v in a.values()),flush=True)
    h,fs=raw.prepare(0,0,0);ans=[[Q(0),Q(0)] for j in range(3)]
    for i,o in enumerate(permutations(bm.labels) if "--full" in sys.argv else [bm.labels]):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        for d,v in enumerate(ans):
            for mode in range(2):v[mode]+=one(h,fs,o,d,mode,X,den)
        if (i+1)%30==0:print(i+1,"orders",flush=True)
    for j,v in enumerate(ans):print("metric prefix",j,"one,pair",*v,sum(v),flush=True)
    print("A right metric HCC",sum(map(sum,ans)),flush=True)
if __name__=="__main__":main()
