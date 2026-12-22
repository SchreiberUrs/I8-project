"""Raw form and metric ports of the reduced rigid current, with zero, one or two right marks."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement,permutations
from math import lcm,prod
from time import monotonic
from hashlib import sha256
from pathlib import Path
import json,sys
import numpy as np
import hard_batched_mixed as mx
import hard_cs_reduced as red
pos,bm,hp,cs,raw,r=red.pos,red.bm,red.hp,red.cs,red.raw,red.r
axes=(0,1,2,3,4,10)
keys=[()]+[(a,) for a in axes]+[S for S in combinations_with_replacement(axes,2) if S!=(10,10)]

def scale(o,fs):
    return prod(fs[i][2] for i in o)*lcm(2*6**3,*(24*12**d*6**(4-d) for d in range(3)))

def geometry(h,o,sites,qr):
    ps=[p for p,w in qr]
    routes=[bm.route(h,o,p,sites) for p in ps]
    P=[]
    for j in range(6):
        a=np.array([[dict(x[j]).get(i,0) for x in routes] for i in range(5)],dtype=object)
        P.append(tuple((i,v) for i,v in enumerate(a) if np.any(v)))
    return P

def measure(P,qr,D):
    R=dict(P[-1]);mom=[]
    for group in (False,True):
        rows=[];ks=[]
        for k in keys:
            if (10 in k)!=group or any(a!=10 and a not in R for a in k):continue
            w=np.array([int(D*v/sum(p)**(4+len(k))) for p,v in qr],dtype=object)
            for a in k:
                if a!=10:w=w*R[a]
            ks.append(k);rows.append(w)
        mom.append((ks,np.array(rows,dtype=object)))
    return mom

def right(P,fs,o,end,src):
    z={src:1};y={}
    for j in reversed(range(end,5)):
        F=fs[o[j]][1];L,R=P[j:j+2]
        z,y=mx.bos(z,F,L,R),mx.plus(mx.bos(y,F,L,R),mx.bos(z,F,raw.normal,raw.normal))
        if not z and not y:break
    return z,y

def path(P,fs,o,d,pair,src):
    z,y=right(P,fs,o,d+1+pair,src)
    if pair:
        return {},mx.lin(z,P[0],lambda ax,j:red.second(fs[o[0]][1],fs[o[1]][1],ax,j))
    F=fs[o[d]][1]
    def step(z,L,R):
        col=lambda ax,j:red.first(F,ax,j)
        return mx.plus(mx.lin({j:v for j,v in z.items() if j<0},L,col),
                       mx.lin({j:v for j,v in z.items() if j>0},R,col))
    z,y=step(z,P[d],P[d+1]),mx.plus(step(y,P[d],P[d+1]),step(z,raw.normal,raw.normal))
    for j in reversed(range(d)):
        F=fs[o[j]][1]
        z=mx.operate(z,lambda a:pos.gamma(F,a));y=mx.operate(y,lambda a:pos.gamma(F,a))
        z,y=mx.lin(z,P[j],bm.slash),mx.plus(mx.lin(y,P[j],bm.slash),mx.lin(z,raw.normal,bm.slash))
    return z,y

def moment_rows(h,fs,o,qr,D,vert,out):
    allsrc=bm.pf.bp.allH+bm.pf.bp.allC
    for pair in (0,1):
        if pair and (o[0]>o[1] or 8 not in o[:2]):continue
        P=geometry(h,o,(0,0 if pair else 1,2,3,4,5),qr);W=measure(P,qr,D)
        for d in ((0,) if pair else range(3)):
            if 8 in o[:d]:break
            norm=(2 if pair else 24)*12**d*6**(4-d-pair)*prod(fs[i][2] for i in o)
            assert vert%norm==0;sc=vert//norm
            for src in allsrc:
                z,y=path(P,fs,o,d,pair,src)
                for (ks,weight),Z in zip(W,(y,z)):
                    for m,v in Z.items():
                        arr=weight@v if isinstance(v,np.ndarray) else weight.sum(axis=1)*v
                        for key,c in zip(ks,arr):
                            if c:out[m,src,key]+=int(c)*sc

def main():
    h,fs=raw.prepare(0,0,0);qr=hp.rule(3);D=lcm(*((v/sum(p)**k).denominator for p,v in qr for k in (4,5,6)))
    vert=scale(bm.labels,fs);out=defaultdict(int);start=monotonic();full="--full" in sys.argv
    for i,o in enumerate(permutations(bm.labels) if full else [bm.labels]):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        moment_rows(h,fs,o,qr,D,vert,out)
        if (i+1)%10==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    reads,rd,_=cs.sewn_mixed()
    ans=Q(sum(out[m,src,(a,)]*c for src,x in reads.items() for a,z in x.items() for m,c in z.items()),D*vert*rd)
    print("A moment table",sum(bool(c) for c in out.values()),"unit CS",ans,"seconds",round(monotonic()-start,1),flush=True)
    if full:assert ans==sum(map(sum,red.EXPECTED))
    if "--save" in sys.argv:
        assert full
        data={"fixture":0,"orientation":0,"axis":0,"labels":bm.labels,"orders":120,"denominator":str(D*vert),
              "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "components":[[m,j,list(k),str(c)] for (m,j,k),c in sorted(out.items()) if c]}
        (cs.HERE/"hard-first-rigid-moments.json").write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
if __name__=="__main__":main()
