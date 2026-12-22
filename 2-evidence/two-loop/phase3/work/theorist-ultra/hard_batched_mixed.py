"""Exact simultaneous evaluation over simplex nodes; first and second right momentum marks."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import lcm,prod
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json,sys
import numpy as np
import hard_pauli as hp
raw,r,B=hp.raw,hp.r,hp.B
HERE=raw.pf.HERE
PINS={"hard_raw_line.py":hp.PIN,"hard-first-marked.json":"329f31d8b6a835c722dd14d335c8289216332b33c4b711e558840dec6db34eef"}
def clean(z):return {k:a for k,a in z.items() if np.any(a)}

def plus(*zs):
    out={}
    for z in zs:
        for k,v in z.items():out[k]=out[k]+v if k in out else v
    return clean(out)

def operate(z,col):
    out={}
    for j,v in z.items():
        for k,b in col(j):
            if k in out:out[k]=out[k]+v*b
            else:out[k]=v*b
    return clean(out)

def lin(z,p,col):
    out={}
    for a,c in p:
        for j,v in z.items():
            C=col(a,j)
            if not C:continue
            t=v*c
            for k,b in C:
                u=t if b==1 else -t if b==-1 else t*b
                out[k]=out[k]+u if k in out else u
    return clean(out)

def bos(z,F,L,R):
    return plus(lin({j:v for j,v in z.items() if j<0},L,lambda a,j:raw.bcol(F,a,j)),
                lin({j:v for j,v in z.items() if j>0},R,lambda a,j:raw.bcol(F,a,j)))

def prepare(h,o):
    rule=hp.rule(3);ps=[p for p,w in rule]; ds=np.array([sum(p) for p in ps],dtype=object)
    route=[raw.route(h,o,p) for p in ps];P=[]
    for j in range(6):
        a=np.array([[dict(x[j]).get(i,0) for x in route] for i in range(5)],dtype=object)
        P.append(tuple((i,v) for i,v in enumerate(a) if np.any(v)))
    def weights(k):
        ws=[w/sum(p)**k for p,w in rule]; D=lcm(*(x.denominator for x in ws))
        return np.array([int(x*D) for x in ws],dtype=object),D
    return P,ds,[weights(k) for k in (6,7)]

def run(h,fs,o,P,ds,src):
    z={src:1};y={};odd=False;den=1
    for j in reversed(range(5)):
        i=o[j];kind,F,fd=fs[i];L,R=P[j:j+2]
        if not z and not y:return {},{},1
        if kind:
            ext=tuple((a,c*ds) for a,c in enumerate(h[i]) if c)
            def conv(v,p,include):
                a=lin(v,p,lambda a,b:raw.mcol(F,a,b,False))
                return plus(a,lin(v,ext,lambda a,b:raw.mcol(F,a,b,True))) if include else a
            J=conv(z,R,True); dJ=plus(conv(y,R,True),conv(z,raw.normal,False))
            z,y=lin(J,L,r.prop),plus(lin(dJ,L,r.prop),lin(J,raw.normal,r.prop))
            den*=324*fd;odd=True
        elif odd:
            V=lambda Z:operate(Z,lambda b:raw.vcol(F,b))
            J=V(z)
            z,y=lin(J,L,r.prop),plus(lin(V(y),L,r.prop),lin(J,raw.normal,r.prop))
            den*=-324*fd
        else:
            z,y=bos(z,F,L,R),plus(bos(y,F,L,R),bos(z,F,raw.normal,raw.normal))
            den*=6*fd
    return z,y,den

def setup(h,fs,o):
    P,ds,ws=prepare(h,o); R=P[-1]; weights=[{},{}]; w1,d1=ws[0];w2,d2=ws[1]
    for a,x in R:
        weights[0][a]=w1*x
        for b,y in R:weights[1][a,b]=w2*x*y
        weights[1][a,10]=weights[1][10,a]=w2*x
    weights[0][10]=w1
    return P,ds,R,weights,(d1,d2)

def one(h,fs,o,second=True):
    P,ds,R,w,den=setup(h,fs,o)
    srcs=[B.wedge(I)[0] for I in combinations(range(11),3) if sum(hp.il.pf.vw(a) for a in I)>=0]
    ans=[defaultdict(int),defaultdict(int)];kden=0
    for src in srcs:
        z,y,nd=run(h,fs,o,P,ds,src)
        if not z and not y:continue
        if kden:assert kden==nd
        kden=nd
        lo,sg=B.lowered(src)
        for a,x in (*R,(10,1)):
            f,b=B.wedge((a,)+B.items(lo))
            if not b:continue
            mult=b*sg
            # z0 accompanies a normal in exactly one of the two right momentum factors.
            for j,v in (z if a==10 else y).items():
                ans[0][j,f]+=mult*int(w[0][a]@v)
                if second:
                    for ax,xx in R:ans[1][j,ax,f]+=mult*int(w[1][a,ax]@v)
            if second and a!=10:
                for j,v in z.items():ans[1][j,10,f]+=mult*int(w[1][a,10]@v)
    return [{k:Q(v,kden*d) for k,v in a.items() if v} for a,d in zip(ans,den)]

def main():
    for name,pin in PINS.items():assert sha256((HERE/name).read_bytes()).hexdigest()==pin
    h,fs=raw.prepare(0,0,0);allv=[defaultdict(Q),defaultdict(Q)]
    full="--full" in sys.argv; start=monotonic()
    for i,o in enumerate(permutations(hp.D) if full else [hp.D]):
        if (HERE/"STOP").exists():raise SystemExit("STOP")
        z=one(h,fs,o)
        for t,a in zip(allv,z):
            for k,c in a.items():t[k]+=c
        if (i+1)%10==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    a,b=map(r.clean,allv)
    if full:
        data=json.loads((HERE/"hard-first-marked.json").read_text())
        assert a=={(j,k):Q(x) for j,k,x in data["components"]}
    else:
        import hard_pauli_labelled as label
        assert a==label.one(h,fs,hp.D,True)
    print("one and two marks",len(a),len(b),"seconds",round(monotonic()-start,1),flush=True)
    if "--save" in sys.argv:
        assert full
        obj={"fixture":0,"orientation":0,"axis":0,"labels":hp.D,"orders":120,"script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
             "components":[[j,i,f,str(c)] for (j,i,f),c in sorted(b.items())]}
        (HERE/"hard-first-twice-marked.json").write_text(json.dumps(obj,separators=(",",":"))+"\n",encoding="utf-8")
if __name__=="__main__": main()
