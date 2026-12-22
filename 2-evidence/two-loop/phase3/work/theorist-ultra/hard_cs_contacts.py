"""Six-propagator contacts on the marked all-form path at the CS action junction."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from time import monotonic
import sys
import hard_flux_contact as fc
pos,cs,bm,raw,r,s,hp=fc.pos,fc.cs,fc.bm,fc.raw,fc.r,fc.s,fc.hp

def contact(P,fs,o,d,mode,src):
    z,y=pos.incoming(P,fs,o,d+1+mode,src)
    if not z and not y:return {},{}
    F=fs[o[d]][1]
    if mode:
        G=fs[o[d+1]][1]
        j4=lambda j:fc.J4(F,G,j)
        z=cs.act(z,j4);y=cs.act(y,j4)
        z,y=raw.lin(z,P[d],fc.metric_slash),s.add((1,raw.lin(z,bm.n,fc.metric_slash)),(1,raw.lin(y,P[d],fc.metric_slash)))
    else:
        col=lambda j:fc.marked(F,j)
        z=cs.act(z,col);y=cs.act(y,col)
    z,y=raw.lin(z,P[d],bm.slash),s.add((1,raw.lin(z,bm.n,bm.slash)),(1,raw.lin(y,P[d],bm.slash)))
    return pos.prefix(P,fs,o,d,z,y)

def one(h,fs,o,d,mode,reads,den):
    if 8 in o[:d] or d>=3 or d+1+mode>=5:return Q(0)
    # All right sources are C; at least one ordinary vertex must generate an H.
    if mode and o[d]>o[d+1]:return Q(0)
    sites=list(range(6))
    if mode:sites[d+1]=d
    den*= (8 if mode else 24)*12**d*6**(4-d-mode)*prod(fs[i][2] for i in o)
    ans=Q(0)
    for w,pts in hp.il.rule(2):
        val=0
        for p in pts:
            P=bm.route(h,o,p,sites)
            for src,axes in reads.items():
                z,y=contact(P,fs,o,d,mode,src)
                val+=cs.dot(axes.get(10,{}),z)
                for ax,x in P[-1]:
                    if ax in axes:val+=x*cs.dot(axes[ax],y)
        ans+=w*val/(den*sum(pts[0])**5)
    return ans

def main():
    h,fs=raw.prepare(0,0,0);reads,den,_=cs.sewn_mixed();start=monotonic()
    sums=[[Q(0),Q(0)] for _ in range(3)];counts=[[0,0] for _ in range(3)]
    os=permutations(bm.labels) if "--full" in sys.argv else [bm.labels]
    for i,o in enumerate(os):
        if (cs.HERE/"STOP").exists():raise SystemExit("STOP")
        for d,row in enumerate(sums):
            for mode in range(2):
                a=one(h,fs,o,d,mode,reads,den)
                row[mode]+=a;counts[d][mode]+=bool(a)
                if not i:print("first",d,"HF mix,HHFF =",mode,a,flush=True)
        if (i+1)%20==0:print(i+1,"orders",round(monotonic()-start,1),flush=True)
    for i,row in enumerate(sums):print("position",i,"HF, HHFF",*row,"nonzeros",counts[i],flush=True)
    for sign in (1,-1):print("prefix sign",sign,"contacts sum",sum(sign**i*sum(v) for i,v in enumerate(sums)),flush=True)
if __name__=="__main__":main()
