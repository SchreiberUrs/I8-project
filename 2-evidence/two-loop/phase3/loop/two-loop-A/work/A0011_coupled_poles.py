"""Signed ten-part GX inner sewing of the raised-low spin-three projection."""
import A0011_coupled_low as c
import A0011_3111_low_poles as old
from A0011_velocity_source import make
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import numpy as np,json,sys
W=c.W;bw=c.bw;read=c.read;controls=c.controls;digest=c.digest;F=old.F
@cache
def groups(group,r):
    v=defaultdict(list)
    for ws,z in c.seed(group,r).items():
        if ws[0].bit_count()==4:v[ws[:2]].append((ws[2:],int(z)))
    return v
def compute(group,i,rs,beta):
    # Lift the physical normal as eta=s_i e. The additional soft-emitter
    # power belongs to the target as well as to the null rotation in geom.
    ex=(3,4,5,6);tar=c.target(group,i)
    setup="""F.ctx=fmpq_mpoly_ctx.get(('a','b','c','d','eta'));F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    deg=dict(zip((3,4,5,6),tar0));tar=tuple(cumul(tuple(deg[k] for k in order)))+(1,);caps=tuple(x+y for x,y in zip(tar,extra+(0,)))
    F.ring=F.Box(caps);ss=[F.Q(F.ctx.term(1,tuple(int(j>=order.index(k)) for j in range(4))+(0,))) for k in range(3,7)]
    L,R,D,pre,z=geom(i,beta,rs,F,ss,F.Q(F.G[4]));pre=pre/z
"""
    import inspect
    src=inspect.getsource(old.compute);a=src.index('F.ctx=');b=src.index('    pp=',a)
    alt=make(old.compute,[(src[a:b],setup),('unit[(0,)*4]','unit[(0,)*5]'),('F.fmpq(v)/840','F.fmpq(v)')],dict(group=lambda r:groups(group,r),tar0=tar,geom=c.geom))
    return alt(i,rs,beta,True,ex)
def main(group):
    controls();flags=read(bw/'B7-hard-flags.json')['3111/1+']['flags'];paths=[[(4,-4),(2,3),(-1,2),(4,-3)]] if group=='3321' else [[u,(2,3),v,w] for u,v,w in ([(y,-x) for x,y in f] for f in flags)]
    fp=W/f'A0011-{group}-low-graviton-exchange.json';sig={p.name:digest(p) for p in (Path(__file__),W/'A0011_coupled_low.py',W/'A0011_3111_low_poles.py',W/'A0010_Qinner.py',bw/'B7-small-velocity.json')}
    d=read(fp) if fp.exists() else dict(inputs=sig,roots={});assert d['inputs']==sig
    def save():
        h=fp.with_suffix('.partial');h.write_text(json.dumps(d,separators=(',',':')));c.low.robust(h,fp)
    for j,rs in enumerate(paths):
        for beta in (1,-2):
            s=[Q(0),Q(0)]
            for i in (0,1,2,4,5,6):
                controls();key=f'{j}/{beta}/{i}'
                if key not in d['roots']:
                    d['roots'][key]=compute(group,i,rs,beta);save();print(group,key,flush=True)
                s=[v+sum(map(Q,r)) for r,v in zip(d['roots'][key],s)]
            if beta==1:prior=s
            else:assert s==prior,(group,j,s,prior)
        d.setdefault('summary',{})[str(j)]=list(map(str,s));save()
if __name__=='__main__':main(sys.argv[1])
