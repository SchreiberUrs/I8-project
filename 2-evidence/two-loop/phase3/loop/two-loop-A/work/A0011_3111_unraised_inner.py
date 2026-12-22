"""Fully ordered ten-part GX exchange of either unraised 3111 k1 spinor.
The marked variable is smallest for this attachment before adding its outer wall."""
from A0011_3111_unraised_spinor import a,c,geo,raw,target,W,bw,central,make
import A0011_3111_low_poles as old
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
import inspect,json,sys
F=old.F
@cache
def groups(j,r,ch):
    out=defaultdict(list)
    for k,v in raw(j,r,ch).items():
        ws=sorted(a.unpack(k))
        if ws[0].bit_count()==4:out[tuple(ws[:2])].append((tuple(ws[2:]),v))
    return out
def compute(j,i,rs,beta,higher,ch):
    tar=target(j,i,higher);order=(j,*[k for k in range(3,7) if k!=j]);extra=(0,0,4,6)
    setup="""axes=4+int(higher);F.ctx=fmpq_mpoly_ctx.get(tuple('abcde'[:axes]));F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    tar=tuple(cumul(tuple(target0[k-3] for k in order)))+((1,) if higher else ());caps=tuple(x+y for x,y in zip(tar,extra+((0,) if higher else ())))
    F.ring=F.Box(caps);ss=[F.Q(F.ctx.term(1,tuple(int(m>=order.index(k)) for m in range(4))+((0,) if higher else ()))) for k in range(3,7)]
    L,R,D,pre,z=geometry(mark,i,rs,beta,higher,ch,F,ss,F.Q(F.G[4]) if higher else F.const(0))
"""
    src=inspect.getsource(old.compute);lo=src.index('F.ctx=');hi=src.index('    pp=',lo)
    alt=make(old.compute,[(src[lo:hi],setup),('unit[(0,)*4]','unit[(0,)*axes]')],dict(group=lambda r:groups(j,r,ch),target0=tar,geometry=geo,mark=j,ch=ch))
    return alt(i,rs,beta,higher,order,extra)
def main(j,jobs):
    flags=c.read(bw/'B7-hard-flags.json')['3111/1+']['flags'];paths=[central.FLAGS[0]]+[[u,(2,3),v,w] for u,v,w in ([(y,-x) for x,y in f] for f in flags)]
    fp=W/f'A0011-3111-mark{j}-inner-spinor.json';files=[Path(__file__),W/'A0011_3111_unraised_spinor.py',W/'A0011_3111_low_poles.py',W/'A0010_Qinner.py',bw/'B7-small-velocity.json',bw/'B6-3111-Q-poles-0.json']
    sig={p.name:c.digest(p) for p in files};d=c.read(fp) if fp.exists() else dict(inputs=sig,roots={});assert d['inputs']==sig
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(d,separators=(',',':')));a.robust(tmp,fp)
    for k in jobs:
        for ch in (('y',) if not k else ('y','z')):
            for beta in ((1,) if not k else (1,-2)):
                totals=[Q(0),Q(0)]
                for i in range(7):
                    if i==j:continue
                    c.controls();key=f'{k}/{ch}/{beta}/{i}'
                    if key not in d['roots']:d['roots'][key]=compute(j,i,paths[k],beta,bool(k),ch);save();print(j,key,flush=True)
                    totals=[u+sum(map(Q,q)) for u,q in zip(totals,d['roots'][key])]
                if not k:assert totals==[Q(v[0]) for v in c.read(bw/'B6-3111-Q-poles-0.json')['summary'][str(j)]]
                if beta==1:prior=totals
                else:assert prior==totals,(j,k,ch,prior,totals)
            d.setdefault('summary',{})[f'{k}/{ch}']=list(map(str,totals));save()
if __name__=='__main__':main(int(sys.argv[1]),list(map(int,sys.argv[2:])) or range(5))
