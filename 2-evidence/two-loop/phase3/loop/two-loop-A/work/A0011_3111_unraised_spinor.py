"""Holomorphic residue of each unraised k1 gravitino on the 3111 raised-k1 flag.
Keep the labelled exterior masks in their original order. At the marked leg a
second selector occurs only with the first one. This removes the exceptional
shared-row correction from every determinant."""
import A0011_coupled_low as c
from A0011_transverse_rows import ordinary
from A0011_velocity_source import make
from A0011_low_mhv import br,frames,central
from A0011_source_frame import block,complement
from A0010_modcut import JL,J as eps
from collections import Counter
from functools import cache
from types import FunctionType
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,sys
W=c.W;bw=c.bw;a=c.low
@cache
def raw(j,r,ch):
    if ch=='y':
        return dict((int(k),int(v)) for k,v in np.load(bw/f'B6-3111-r{r}-c{j-2}.npy'))
    row=make(ordinary.row,[('caps=(2,2,4)','caps=(2,6,6)'),('record(0,(h==1)&allok,(8-h)*W[2])','pass'),
            ('if n==2:record(1,(h==2)&allok,SCALE)','if n==0:record(1,(h==0)&allok,SCALE)'),('(h>=2)','(h>=0)')],{})
    doc=c.read(bw/'B7-small-velocity.json')['groups']['3111'][r];z={k:int(Q(v)) for i,k,v in doc['z'] if i==6}
    assert all(Q(v).denominator==1 for i,k,v in doc['z'] if i==6)
    return row(z)[j-2]
@cache
def probes(j,r,ch,b):
    v=Counter()
    for k,q in raw(j,r,ch).items():
        w=tuple(sorted(a.unpack(k)));assert all(((x>>(2*(j-3)))&3)!=2 for x in w)
        assert len({x.bit_count() for x in w})==1
        if w[0].bit_count()==b+2:v[w]+=q
    v={w:q for w,q in v.items() if q}
    if not v:return [],None,None
    words=sorted({h for w in v for h in w});idx={h:n for n,h in enumerate(words)}
    pairs=[sorted({w[o:o+2] for w in v}) for o in (0,2)];K=np.zeros(tuple(map(len,pairs)),object)
    for w,q in v.items():K[pairs[0].index(w[:2]),pairs[1].index(w[2:])]=q
    return words,[np.array([[idx[h] for h in w] for w in p]).T for p in pairs],K
def geo(j,i,rs,beta,higher,ch,F,ss,e):
    order=[j,*[k for k in range(3,7) if k!=j]];t=ss[j-3];si=ss[i-3] if i>=3 else F.const(1)
    xi=list(central.XI);eta=e*si;one=F.const(1);zero=F.const(0)
    if ch=='y':xi[0]+=eta
    fr=FunctionType(frames.__code__,dict(frames.__globals__,F=F))
    def line(z):
        if higher:
            ls,rt=fr([ss[k-3] for k in order],[rs[k-3] for k in order],[xi[k-3] for k in order],z,beta)
            idx=[0,1,2,*[3+order.index(k) for k in range(3,7)]]
            return [ls[k] for k in idx],[rt[k] for k in idx]
        hard=[np.array([one,zero],object) for _ in range(3)];ell=[np.array([x,one],object) for x in xi]
        ell[j-3]+=np.array([z,z*beta],object)
        for h in (0,1):
            for l,r,s in zip(ell,rs,ss):hard[h]=hard[h]-l*(r[h]*s)
        return hard+ell,[(1,0),(0,1),(-1,-1),*rs]
    def ang(z):l,r=line(z);return br(l[j],l[i])
    h=ang(zero);b=(ang(one)-ang(-one))/2;p=(ang(one)+ang(-one))/2-h;assert F.h(b)
    z=-h/b
    for _ in range(5):z-=ang(z)/(b+2*p*z)
    assert not ang(z) and F.h(z)
    l,r=line(z);v=next(v for v in (0,1) if F.h(l[j][v]));rho=F.const(l[i][v])/l[j][v]
    n=([-ss[0]/3]*3+[one,zero,zero,zero]) if ch=='z' else [zero]*7
    # The scalar form of the seven-channel trace is z6 = -tau.
    nn=[-7*e*v for v in n];un=[block(h,k,s*si,F) for h,k,s in zip(l,r,nn)]
    bs=[u.copy() for u in un]
    for k in range(3,7):bs[k][:,1]*=ss[k-3]
    assert not np.any(sum(p@eps@p.T for p in bs))
    d=br(r[j],r[i]);assert F.h(d)
    vel=[nn[i]*u-rho*nn[j]*v for u,v in zip(complement(r[i],F),complement(r[j],F))]
    alpha=si*br(vel,r[i])/(rho*d);bi=br(vel,r[j])/d;shared=un[j][:,0]+un[j][:,1]*alpha
    assert not np.any(un[i][:,0]+un[i][:,1]*(si*bi)-shared*rho)
    keep=[k for k in range(7) if k not in (j,i)]
    L=np.column_stack((shared,bs[j][:,1]+bs[i][:,1]*rho,*[bs[k] for k in keep]))
    assert not np.any(L@JL@L.T)
    R,K=F.dar(L,JL);dd=np.column_stack((JL@L.T,K));x=np.zeros((14,13),object)
    x[2*j,0]=x[2*j,1]=x[2*j+1,2]=1;x[2*i,0]=-1/rho;x[2*i+1,0]=-bi/rho;x[2*i+1,2]=rho
    for v,k in enumerate(keep):x[2*k:2*k+2,3+2*v:5+2*v]=np.eye(2,dtype=int)
    return L,R,np.column_stack((x[:,0],x[:,1:]@dd)),-si*rho**2*d/(z*(b+2*p*z)),z
def target(j,i,higher):
    return tuple((1 if k==j else (2 if k in (3,5,6) else 0))+int(higher and k==3)+int(higher and k==i) for k in range(3,7))+((1,) if higher else ())
def exact(j,i,rs,beta,higher,ch):
    J=a.J;tar=target(j,i,higher)
    def geometry(i,beta,rs,balanced):return geo(j,i,rs,beta,higher,ch,J,[J.var(k) for k in range(4)],J.var(4) if higher else J.const(0))
    return make(a.exact,[('target=(2 if higher else 1,2,2)','target=tar')],dict(tar=tar,rows=lambda r,b:probes(j,r,ch,b),geometry=geometry))(i,beta,rs,higher,False)
def main(j,jobs):
    flags=c.read(bw/'B7-hard-flags.json')['3111/1+']['flags']
    paths=[central.FLAGS[0]]+[[u,(2,3),v,w] for u,v,w in ([(y,-x) for x,y in f] for f in flags)]
    fp=W/f'A0011-3111-mark{j}-spinor.json';files=[Path(__file__),W/'A0011_3111_low.py',W/'A0011_source_frame.py',bw/'B7-small-velocity.json',bw/'B6-3111-rational-dual-peer-0.json',bw/'B7-hard-flags.json']+[bw/f'B6-3111-r{r}-c{j-2}.npy' for r in (0,1)]
    sig={p.name:c.digest(p) for p in files};d=c.read(fp) if fp.exists() else dict(inputs=sig,roots={});assert d['inputs']==sig
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(d,separators=(',',':')));a.robust(tmp,fp)
    for k in jobs:
        for ch in (('y',) if not k else ('y','z')):
            for beta in ((1,) if not k else (1,-2)):
                S=np.zeros((2,9),object)
                for i in range(7):
                    if i==j:continue
                    c.controls();key=f'{k}/{ch}/{beta}/{i}'
                    if key not in d['roots']:d['roots'][key]=exact(j,i,paths[k],beta,bool(k),ch);save();print(j,key,flush=True)
                    S+=np.array([[Q(v) for v in row] for row in d['roots'][key]],object)
                if not k:
                    old=c.read(bw/'B6-3111-rational-dual-peer-0.json')['summary'][str(j)]
                    assert S.tolist()==[[Q(v) for v in r[0]] for r in old],(j,S,old)
                if beta==1:prior=S
                else:assert np.array_equal(S,prior),(k,ch,S,prior)
            d.setdefault('summary',{})[f'{k}/{ch}']=[[str(v) for v in row] for row in S];save()
if __name__=='__main__':main(int(sys.argv[1]),list(map(int,sys.argv[2:])) or range(5))
