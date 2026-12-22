"""Signed GX exchange on the higher 3111 raised-low spinor.
Exactly retain all four scales and both labelled alternating tester tensors."""
import A0011_3111_low as a
import A0010_Qinner as I
from A0011_3330_low_exchange import F,cut,cumul,fmpq_mpoly_ctx

from itertools import combinations
from math import prod
from functools import cache
from collections import defaultdict
import json,numpy as np
from pathlib import Path
@cache
def group(r):
    actual=np.load(a.bw/f'B6-3111-r{r}-c0.npy');d=defaultdict(list)
    for k,v in actual:
        w=sorted(a.unpack(int(k)));assert len({x.bit_count() for x in w})==1
        if w[0].bit_count()==4:d[tuple(w[:2])].append((tuple(w[2:]),int(v)))
    return d
def compute(i,rs,beta,higher=True,order=(3,4,5,6),extra=(0,0,4,6)):
    F.ctx=fmpq_mpoly_ctx.get(('a','b','c','d'));F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    deg={3:2 if higher else 1,4:0,5:2,6:2};tar=cumul(tuple(deg[k] for k in order));caps=tuple(x+y for x,y in zip(tar,extra))
    F.ring=F.Box(caps);ss=[F.Q(F.ctx.term(1,tuple(int(j>=order.index(k)) for j in range(4)))) for k in range(3,7)]
    L,R,D,pre,z=a.geometry(i,beta,rs,higher,F,ss)
    if higher:pre=pre/z
    pp=lambda M:np.array([[F.pol(v) for v in row] for row in M],object)
    raw=F.termsdet(pp(D),F.ring);aug=F.termsdet(pp(np.vstack((L,R))),F.ring)
    ab=list(combinations(range(4),2));weights=[group(r) for r in (0,1)]
    words=sorted({v for g in weights for x,vs in g.items() for w in [x,*[t for t,c in vs]] for v in w})
    wv={w:[raw(a.word_ids(w),(0,1,2,3,4,x+5,y+5)) for x,y in ab] for w in words}
    mass={(x,y):cut.mass(L[:,2*x:2*x+2],L[:,2*y:2*y+2]) for x,y in combinations(range(6),2)}
    out=[[],[]]
    for S in list(combinations(range(6),3))[:10]:
        T=tuple(k for k in range(6) if k not in S);m1,m2=[[mass[w] for w in combinations(q,2)] for q in (S,T)]
        m=sum(m1);assert m==sum(m2);pk=F.pol(m);dif=I.minimum(pk);unit=I.quotientfactor(pk,dif);assert unit[(0,)*4],(i,S,dif)
        tgt=tuple(x+y for x,y in zip(tar,dif));assert all(t+d<=c for t,d,c in zip(tgt,dif,caps)),(i,S,tgt,dif,caps)
        box=F.Box(tgt);src=sum(2*prod(v)-m*sum(x*y for x,y in combinations(v,2)) for v in (m1,m2))
        pref=box.mul(box.trim(F.pol(-pre*src/4)),box.inv(box.trim(unit)));rr=[0,0]
        for side in (S,T):
            cols=tuple(2*k+x for k in side for x in (0,1))
            p=[aug((0,1,2,3,4+x,4+y),cols) for x,y in ab]
            for k,g in enumerate(weights):
                rr[k]+=I.term(wv,p,g,box,pref,tgt)+I.term(wv,I.star(p),g,box,pref,tgt)
        for k,v in enumerate(rr):out[k].append(str(F.fmpq(v)/840))
    return out
def main():
    a.controls();rs0=a.central.FLAGS[0];flags=a.read(a.bw/'B7-hard-flags.json')['3111/1+']['flags']
    paths=[rs0]+[[u,(2,3),v,w] for u,v,w in ([(y,-x) for x,y in f] for f in flags)]
    fp=a.W/'A0011-3111-low-exchange.json';sig={p.name:a.digest(p) for p in (Path(__file__),a.W/'A0011_3111_low.py',
      a.W/'A0010_Qinner.py',a.W/'A0010_Qtoric.py',a.bw/'B6-3111-r0-c0.npy',a.bw/'B6-3111-r1-c0.npy',a.bw/'B7-hard-flags.json')}
    d=a.read(fp) if fp.exists() else dict(inputs=sig,roots={});assert sig==d['inputs']
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(d,separators=(',',':')));a.robust(tmp,fp)
    for j,rs in enumerate(paths):
        prior=None
        for beta in ((1,) if not j else (1,-2)):
            sums=[a.Q(0),a.Q(0)]
            for i in (0,1,2,4,5,6):
                a.controls();key=f'{j}/{beta}/{i}'
                if key not in d['roots']:d['roots'][key]=compute(i,rs,beta,bool(j));save();print(key,flush=True)
                sums=[x+sum(map(a.Q,row)) for x,row in zip(sums,d['roots'][key])]
            if prior is not None:assert prior==sums,(j,beta,prior,sums)
            prior=sums
        if not j:assert sums==[0,0]
        d.setdefault('summary',{})[str(j)]=list(map(str,sums));save()
if __name__=='__main__':main()
