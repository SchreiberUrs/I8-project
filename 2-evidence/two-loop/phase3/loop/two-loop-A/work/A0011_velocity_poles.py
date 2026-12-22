"""Ten true six-wave exchange partitions of unraised marked B0 velocity returns.
The physical denominator is inverted on its soft monomial ideal before extracting velocity."""
from A0011_velocity_source import frame,central,make,read,W,bw,rays
import A0010_Qinner as inner
from A0010_ordered import cumul
from A0010_3210_transpose import unpack
from collections import defaultdict
from functools import cache
from types import FunctionType
from flint import fmpq_mpoly_ctx
import json
F=inner.F
@cache
def groups(name,b,j):
    d=read(bw/'B6-3321-coherent.json')[0];ls=d['channels'][name][b];g=defaultdict(list)
    for k,v in ls.items():
        ws=sorted(unpack(int(k)),key=lambda x:((x>>(2*(j-3)))&3)!=2)
        g[tuple(ws[:2])].append((tuple(ws[2:]),v))
    return g
def data():
    return {k:dict(denominator=v) for k,v in read(bw/'B6-3321-coherent.json')[0]['denominators'].items()}
prepared=make(inner.prepared,[("names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]","names=['psi'+str(j-3)]")],dict(groups=groups,data=data))
def get(j,i,th,d,order=1,balanced=True,rs=None,extra=(0,0,2,4)):
    rs=rays() if rs is None else rs
    if not groups('psi'+str(j-3),2,j):return [0]*10
    F.ctx=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','velocity'));F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    class Chart:
        const=staticmethod(F.const);h=staticmethod(F.h);dar=staticmethod(F.dar);solve3=staticmethod(F.solve3)
        @staticmethod
        def setring(shape):
            F.box=shape[:4]
            F.ring=F.Box(tuple(a+b for a,b in zip(cumul(F.box),extra))+(order,))
        @staticmethod
        def var(i):
            t=tuple(int(k>=i) for k in range(4))+(int(i==4),)
            return F.Q(F.ring.trim(F.ctx.term(1,t)))
    with frame(Chart,j,i,order,balanced,rs) as f:
        L,R,row,pre,s=f(j,i,4,th,central.XI,None,d)
        v=prepared(L,R,row,pre,s,j,i,(order,))[0]
    return v
def check():
    q=read(bw/'B6-3321-Q-poles-0.json');src=read(bw/'B6-3321-rational-dual-0.json')
    k='6/1/0';d=src['values'][k]['dir'];z=get(6,0,1,d,0,False,central.FLAGS[0])
    return dict(key=k,parts=list(map(str,z)),archived=q['values'][k])
if __name__=='__main__':print(json.dumps(check(),indent=1))

