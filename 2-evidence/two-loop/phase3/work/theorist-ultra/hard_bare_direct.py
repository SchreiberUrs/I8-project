"""Unpinched seven-propagator Chern-Simons contraction on a selected sewn spin row."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import lcm,prod
from hashlib import sha256
import json,sys
import hard_bare_positions as pos
import ghost_rarita_reduction as gr
cs,bm,hp,raw,s,r,ct,B=pos.cs,pos.bm,pos.hp,pos.raw,pos.s,pos.r,pos.cs.ct,pos.B

@lru_cache(maxsize=None)
def marked(b,j):
    return tuple((m,-c if j>0 else c) for m,c in bm.mark(b,j))

def source(m,fs=None):
    # delta C wedged with the other integrated four-form, then Hodge dual to a source for dC.
    data=(cs.HERE/"hard-first-marked.json").read_bytes(); assert sha256(data).hexdigest()==cs.PIN
    sums=defaultdict(Q); gamma2={k:gr.G(2,{k:1},m) for k in range(32)}
    for j,g,val in json.loads(data)["components"]:
        v,k=divmod(j,32); u=ct.exterior(gamma2[k],{1<<v:1})
        for mask,c in ct.exterior(u,{g:1}).items():
            f=B.full^mask; lo,sign=B.lowered(f)
            sums[lo]-=Q(val)*c*sign*B.wedge(B.items(mask)+B.items(f))[1]/4
    sums=r.clean(sums); den=lcm(*(x.denominator for x in sums.values()))
    U={j:int(c*den) for j,c in sums.items()}
    return [ct.ins(i,U) for i in range(11)],den

def addto(W,k,z):
    if z:W[k]=s.add((1,W.get(k,{})),(1,z))

def unpinched(h,fs,o,dpos,p,m,U,den):
    P=bm.route(h,o,p,range(6))
    def jets(axes):
        Z={0:s.add(*((a,U[i]) for i,a in P[5]))}
        for i,v in enumerate(axes):Z[1<<i]=U[v]
        def push(action,diff):
            W={}
            for k,z in Z.items():
                if not z:continue
                addto(W,k,action(z))
                for i,v in enumerate(axes):
                    if not (1<<i)&k:addto(W,k|(1<<i),diff(z,((v,1),)))
            return W
        for j in reversed(range(dpos,5)):
            F=fs[o[j]][1];L,R=P[j:j+2]
            Z=push(lambda z:raw.bos(z,F,L,R),lambda z,n:raw.bos(z,F,n,n))
        for col in (marked,bm.slash):
            Z=push(lambda z:raw.lin(z,P[dpos],col),lambda z,n:raw.lin(z,n,col))
        for j in reversed(range(dpos)):
            F=fs[o[j]][1]
            Z={k:r.operate(z,lambda a:pos.gamma(F,a)) for k,z in Z.items()}
            Z=push(lambda z:raw.lin(z,P[j],bm.slash),lambda z,n:raw.lin(z,n,bm.slash))
        return Z.get(7,{}).get(m,0)
    return Q(p[dpos]*(jets((10,10,10))+3*sum(jets((10,i,i+5)) for i in range(5))),
             6*den*6**(5-dpos)*12**(dpos+1)*prod(fs[i][2] for i in o)*sum(p)**6)

def main():
    o=tuple(map(int,sys.argv[1]));d=int(sys.argv[2]);ms=list(map(int,sys.argv[3:]))
    h,fs=raw.prepare(0,0,0);reads,den,_=cs.sewn_mixed()
    for m in ms:
        U,denu=source(m)
        read={j:{k:{m:z[m]} for k,z in v.items() if m in z} for j,v in reads.items()}
        read={j:z for j,z in read.items() if z}
        for j,v in read.items():
            for ax,z in v.items():assert Q(U[ax].get(j,0),denu)==Q(z[m],den)
        # Every column of U is a contraction of a common four-form; check exact off-shell transversality.
        A=tuple((i*7)%5-2 for i in range(11))
        assert not bm.gm.ins(A,s.add(*((a,u) for a,u in zip(A,U))))
        c=pos.one(h,fs,o,d,read,den,False)
        v=sum(w*unpinched(h,fs,o,d,p,m,U,denu) for p,w in hp.rule(3))
        assert v==sum(c),(m,c,v)
        print("direct N7 vs pinches",o,d,m,"components",*c,"direct",v,flush=True)
if __name__=="__main__":main()
