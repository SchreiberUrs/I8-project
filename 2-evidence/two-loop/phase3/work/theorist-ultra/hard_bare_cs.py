"""Sew endpoint spin-FP mark to the actual mixed-line current through the Chern-Simons cubic."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations,combinations
from math import prod,lcm
from time import monotonic
from pathlib import Path
import json,sys
import hard_bare_mark as bm
import hard_pauli as hp
raw,s,r,B,ct=bm.raw,bm.s,bm.r,bm.B,bm.ct
HERE=Path(__file__).resolve().parent
PIN="329f31d8b6a835c722dd14d335c8289216332b33c4b711e558840dec6db34eef"

def sewn_mixed():
    data=(HERE/"hard-first-marked.json").read_bytes()
    assert sha256(data).hexdigest()==PIN
    mixed=json.loads(data)["components"]
    W=defaultdict(Q)
    for j,g,q in mixed:
        v,k=divmod(j,32); q=Q(q)
        for m in range(32):
            for z,b in hp.bil(m,k)[1].items():
                if z & (1<<v) or (z|(1<<v))&g: continue
                f=B.full^(z|(1<<v)|g)
                sign=B.wedge(B.items(z)+(v,)+B.items(f)+B.items(g))[1]
                W[m,f]-=b*q*sign/4
    W=r.clean(W); den=lcm(*(x.denominator for x in W.values()))
    tensors={k:int(x*den) for k,x in W.items()}
    reads={}
    for I in combinations(range(11),3):
        src=B.wedge(I)[0]; lo,sg=B.lowered(src)
        axes={}
        for ax in (0,1,2,3,4,10):
            f,c=B.wedge((ax,)+B.items(lo))
            z={m:c*sg*tensors[m,f] for m in range(32) if c and (m,f) in tensors}
            if z: axes[ax]=z
        if axes: reads[src]=axes
    return reads,den,len(W)

@lru_cache(maxsize=None)
def left(j):
    if j<0:
        i,k=B.sym_indices(j)
        tr=(1+int(i!=k))*int(i==r.dual(k))
        return ((31,-3*tr),) if tr else ()
    return tuple((m,-2*c) for m,c in r.blade(B.items(j),31))

@lru_cache(maxsize=None)
def previous(F,j):
    if j<0:return ()
    V={1<<i:-bm.gm.ip(ct.ins(r.dual(i),dict(F)),{j:1}) for i in range(11)}
    return tuple((m,6*c) for m,c in ct.gamma(V,bm.ep).items() if c)

def act(z,col):
    return r.operate(z,col)

def path(P,fs,o,src,shift):
    step=4
    z={src:1}; y={}
    while step>=shift:
        F=fs[o[step]][1]; L,R=P[step:step+2]
        y=s.add((1,raw.bos(y,F,L,R)),(1,raw.bos(z,F,bm.n,bm.n)))
        z=raw.bos(z,F,L,R); step-=1
        if not z and not y: return {},{}
    if not shift:return act(z,left),act(y,left)
    F=fs[o[0]][1]
    t=act(z,lambda j:previous(F,j)); u=act(y,lambda j:previous(F,j))
    return raw.lin(t,P[0],bm.slash),s.add((1,raw.lin(t,bm.n,bm.slash)),(1,raw.lin(u,P[0],bm.slash)))

def check(h,fs):
    p=(1,2,3,4,5,6); src=289; o=bm.labels
    target=bm.collapsed(h,fs,o,p,src)
    for shift in (0,1):
        P=bm.route(h,o,p,(0,0 if shift else 1,2,3,4,5))
        z,y=path(P,fs,o,src,shift)
        assert s.add((Q(1,24*6**(5-shift)*prod(fs[i][2] for i in o)*sum(p)**4),y))==target[shift]

def dot(read,X): return sum(x*read.get(k,0) for k,x in X.items())

def one(h,fs,o,reads,den):
    ans=[Q(0),Q(0)]
    for shift in (0,1):
        for w,pts in hp.il.rule(2):
            part=0
            for p in pts:
                P=bm.route(h,o,p,(0,0 if shift else 1,2,3,4,5))
                for src,axes in reads.items():
                    z,y=path(P,fs,o,src,shift)
                    part+=dot(axes.get(10,{}),z)
                    for ax,x in P[-1]:
                        if ax in axes:part+=x*dot(axes[ax],y)
            ans[shift]+=w*part/(den*24*6**(5-shift)*prod(fs[i][2] for i in o)*sum(pts[0])**5)
    return ans

if __name__=="__main__":
    h,fs=raw.prepare(0,0,0); check(h,fs)
    reads,den,size=sewn_mixed()
    print("signed mixed read",size,"components,",len(reads),"three-form sources",flush=True)
    ans=[Q(0),Q(0)]; counts=[0,0,0]; start=monotonic()
    orders=permutations(bm.labels) if "--full" in sys.argv else [bm.labels]
    for i,o in enumerate(orders):
        if (HERE/"STOP").exists():raise SystemExit("STOP")
        a=one(h,fs,o,reads,den)
        if not i:print("first order vs 120 mixed",*a,sum(a),flush=True)
        for t,x in enumerate(a):ans[t]+=x; counts[t]+=bool(x)
        counts[2]+=bool(sum(a))
        if (i+1)%20==0:print(i+1,"orders",round(monotonic()-start,1),"seconds",flush=True)
    print("CS rigid mark, terms and sum",*ans,sum(ans),"nonzero counts",counts,flush=True)
