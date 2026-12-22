"""The raised-k1 missing-graviton graph as one lowering of a spin-three highest tensor.
A tilted highest positive graviton has unscaled companion r+eta*l. A marked
projective derivative transports its momentum out of the four-plane. Differentiating
the tilt combines the spin lowering and the physical transverse derivative."""
import A0011_3111_low as low
from A0011_velocity_source import make
from A0011_source_frame import block,complement
from A0011_low_mhv import frames,br,central
from A0010_modcut import JL,J as smallJ
from B6_ordinary_3321 import specs
from functools import cache
from fractions import Fraction as Q
from types import FunctionType
from collections import Counter
from pathlib import Path
from itertools import combinations
import numpy as np,json
W=low.W;bw=low.bw;read=low.read;controls=low.controls;digest=low.digest
@cache
def seed(group,r):
    src=read(bw/'B7-small-velocity.json')['groups'][group][r];rr={w:Q(c) for j,w,c in src['z'] if j==6}
    out=Counter()
    for k,c in rr.items():
        fs=[[(k>>(8*j+2*f))&3 for j in range(4)] for f in range(4)]
        sg=(-1)**sum(fs[f][j].bit_count()*fs[g][m].bit_count() for j in range(4) for m in range(j+1,4) for f in range(4) for g in range(f))
        ws=[]
        for f,occ in enumerate(fs):
            x=specs(occ[0],sum(a<<(2*j) for j,a in enumerate(occ[1:])),f).T
            a=next(a for a in x if not any(a[2:]));ws.append(int(a[0]));sg*=int(a[1])
        assert all((w&3)==1 for w in ws);out[tuple(sorted(ws))]+=c*sg
    return {w:c for w,c in out.items() if c}
@cache
def probes(group,r,b):
    d={w:v for w,v in seed(group,r).items() if w[0].bit_count()==2+b};assert all(len({q.bit_count() for q in w})==1 for w in d)
    if not d:return [],None,None
    words=sorted({h for w in d for h in w});lk={h:i for i,h in enumerate(words)};l=sorted({w[:2] for w in d});rr=sorted({w[2:] for w in d});K=np.zeros((len(l),len(rr)),object)
    for w,c in d.items():assert c.denominator==1;K[l.index(w[:2]),rr.index(w[2:])]=int(c)
    return words,[np.array([[lk[h] for h in w] for w in a]).T for a in (l,rr)],K
def geom(i,beta,rs,F,ss,e):
    t=ss[0];si=ss[i-3] if i>=3 else F.const(1);eta=e*si;zero=F.const(0);one=F.const(1)
    fr=FunctionType(frames.__code__,dict(frames.__globals__,F=F))
    def ang(z):
        l,r=fr(ss,rs,central.XI,z,beta);return br(l[3],l[i])
    p=ang(zero);b=(ang(one)-ang(-one))/2;c=(ang(one)+ang(-one))/2-p;assert F.h(b) and not F.h(c)
    z=-p/b
    for _ in range(5):z-=ang(z)/(b+2*c*z)
    assert not ang(z) and F.h(z)
    l,r=fr(ss,rs,central.XI,z,beta);h=next(h for h in range(2) if F.h(l[3][h]));rho=F.const(l[i][h])/l[3][h]
    n=[-t*z*eta/3]*3+[z*eta,zero,zero,zero];un=[]
    for k in range(7):
        if k==3:
            a=complement(r[k],F);un.append(np.array([[l[k][0],eta*central.XI[0]],[l[k][1],eta],[z*eta*a[0],r[k][0]],[z*eta*a[1],r[k][1]]],object))
        else:un.append(block(l[k],r[k],n[k],F))
    base=[p.copy() for p in un]
    for k in range(3,7):base[k][:,1]*=ss[k-3]
    assert not np.any(sum(p@smallJ@p.T for p in base))
    d=br(r[3],r[i]);assert F.h(d)
    A=complement(r[i],F);B=complement(r[3],F)
    v=[(-t*z*e/3 if i<3 else zero)*a-rho*z*e*b for a,b in zip(A,B)]
    alpha=si*br(v,r[i])/(rho*d);bi=br(v,r[3])/d
    shared=un[3][:,0]+un[3][:,1]*alpha
    assert not np.any(un[i][:,0]+un[i][:,1]*(si*bi)-shared*rho)
    keep=[k for k in range(7) if k not in (3,i)];L=np.column_stack((shared,base[3][:,1]+base[i][:,1]*rho,*[base[k] for k in keep]));assert not np.any(L@JL@L.T)
    R,K=F.dar(L,JL);dd=np.column_stack((JL@L.T,K));x=np.zeros((14,13),object)
    x[6,0]=x[6,1]=1;x[2*i,0]=-1/rho;x[2*i+1,0]=-bi/rho;x[2*i+1,2]=rho
    for k,g in enumerate(keep):x[2*g:2*g+2,3+2*k:5+2*k]=np.eye(2,dtype=int)
    # The negative tilt coefficient gives y times the lowering minus tau
    # times the highest. Multiply once by the seven-dimensional trace.
    pre=7*si*rho**2*d/(z*(b+2*c*z))
    return L,R,np.column_stack((x[:,0],x[:,1:]@dd)),pre,z
def target(group,i):
    k=(1,3,3,2) if group=='3321' else (1,3,1,1)
    return (3,*[3-k[j-3]+int(j==i) for j in (4,5,6)],1)
def exact(group,i,beta,rs):
    J=low.J
    def geometry(i,beta,rs,balanced):return geom(i,beta,rs,J,[J.var(k) for k in range(4)],J.var(4))
    fn=make(low.exact,[('target=(2 if higher else 1,2,2)','target=tar'),('4*840*dp','4*dp')],dict(tar=target(group,i),rows=lambda r,b:probes(group,r,b),geometry=geometry))
    return fn(i,beta,rs)
def main(group):
    controls();flags=read(bw/'B7-hard-flags.json');paths=[[(4,-4),(2,3),(-1,2),(4,-3)]] if group=='3321' else [[a,(2,3),b,c] for a,b,c in ([(y,-x) for x,y in f] for f in flags['3111/1+']['flags'])]
    fp=W/f'A0011-{group}-low-graviton.json';sig={p.name:digest(p) for p in (Path(__file__),W/'A0011_3111_low.py',W/'A0011-3330-normal-unit.json',
      W/'A0011-normal-metric.json',bw/'B7-small-velocity.json',bw/'B7-hard-flags.json')}
    d=read(fp) if fp.exists() else dict(inputs=sig,roots={});assert d['inputs']==sig
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(d,separators=(',',':')));low.robust(tmp,fp)
    for j,rs in enumerate(paths):
        for beta in (1,-2):
            s=np.zeros((2,9),object)
            for i in (0,1,2,4,5,6):
                controls();key=f'{j}/{beta}/{i}'
                if key not in d['roots']:
                    d['roots'][key]=exact(group,i,beta,rs);save();print(group,key,flush=True)
                s+=np.array([[Q(v) for v in row] for row in d['roots'][key]],object)
            if beta==1:prior=s
            else:assert np.array_equal(prior,s),(group,j,prior,s)
        d.setdefault('summary',{})[str(j)]=[[str(a) for a in row] for row in s];save()
if __name__=='__main__':
    import sys
    main(sys.argv[1])
