"""Ten signed physical GX exchange partitions on each higher 3330 low cut.
Keep all four soft scales through division. The physical normal is rescaled
by the raised-high scale to clear the little-frame denominator at its pole."""
import A0011_3330_low_Q as low
import A0010_Qinner as inner
from A0011_low_mhv import frames as frame0
from A0011_velocity_source import make
from A0010_ordered import cumul
from A0011_source_frame import cut
from flint import fmpq_mpoly_ctx
from types import FunctionType
from itertools import combinations
from functools import cache
from math import prod
from pathlib import Path
import inspect,json,numpy as np
F=inner.F;W=low.W;read=low.read;controls=low.controls;digest=low.digest
src=inspect.getsource(low.mod.makecut)
base=make(low.mod.makecut,[(src[src.index('    D=F.pack'):],'''    pre=-si*rho**2*d/(z*(b+2*c*z))
    return L,R,np.column_stack((X[:,0],X[:,1:]@dd)),ix,pre
'''),('F.setring((2,2,1,1));t,s,e,y=[F.var(j) for j in range(4)]','t,s,t5,t6=[mon(k) for k in range(4)];e=F.Q(F.G[4]);y=F.const(0)'),
('sc=[t,s,zero,zero]','sc=[t,s,t5,t6]'),('si=s if i==4 else one','si=sc[i-3] if i>=3 else one')],
dict(F=F,frames=FunctionType(frame0.__code__,dict(frame0.__globals__,F=F)),mon=lambda k:F.Q(F.ctx.term(1,tuple(int(j>=k) for j in range(4))+(0,)))))
def run(i,beta,extra=(0,0,4,6),order=(3,4,5,6)):
    controls();F.ctx=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','normal'));F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    rs=[(4,-3),(4,-4),(2,3),(-1,2)];deg={3:2,4:2,5:0,6:0};tar=tuple(cumul(tuple(deg[k] for k in order)))+(1,)
    caps=tuple(x+y for x,y in zip(tar[:4],extra))+(1,);F.ring=F.Box(caps)
    base.__globals__['mon']=lambda k:F.Q(F.ctx.term(1,tuple(int(j>=order.index(k+3)) for j in range(4))+(0,)))
    L,R,D,ix,pre=base(i,beta,rs);ix1=ix.copy();ix1[4]-=1
    pp=lambda M:np.array([[F.pol(v) for v in row] for row in M],object)
    raw=F.termsdet(pp(D),F.ring);aug=F.termsdet(pp(np.vstack((L,R))),F.ring)
    ab=list(combinations(range(4),2))
    uv=[[raw(tuple(r),tuple(range(5))+(a+5,b+5)) for a,b in ab] for r in (ix,ix1)]
    mass={(a,b):cut.mass(L[:,2*a:2*a+2],L[:,2*b:2*b+2]) for a,b in combinations(range(6),2)}
    hs=[];out=[]
    for side in list(combinations(range(6),3))[:10]:
        rest=tuple(k for k in range(6) if k not in side);a,b=[[mass[x] for x in combinations(g,2)] for g in (side,rest)]
        m=sum(a);assert m==sum(b)
        pk=F.pol(m);dif=inner.minimum(pk);unit=inner.quotientfactor(pk,dif);assert unit[(0,)*5] and not dif[-1],(i,side,dif)
        tgt=tuple(x+y for x,y in zip(tar,dif));assert all(t+d<=c for t,d,c in zip(tgt,dif,caps)),(i,side,tgt,dif,caps)
        box=F.Box(tgt);src=sum(2*prod(v)-m*sum(x*y for x,y in combinations(v,2)) for v in (a,b))
        # -pre * source / 4 from GX sewing; -28/6 from the B7 trace.
        pref=box.mul(box.trim(F.pol(pre*src*7/6)),box.inv(box.trim(unit)))
        z=F.zero
        for ids in (side,rest):
            cols=tuple(2*k+x for k in ids for x in (0,1))
            p=[aug((0,1,2,3,4+a,4+b),cols) for a,b in ab]
            for v in (p,inner.star(p)):
                u,w=[sum((box.mul(box.trim(h),box.trim(t)) for h,t in zip(r,v) if h and t),F.zero) for r in uv]
                z+=box.mul(box.mul(u,u),box.mul(u,w))
        out.append(str(box.mul(pref,z)[tgt]));hs.append(dif)
    return out,hs
def main():
    controls();fp=W/'A0011-3330-low-exchange.json';src=[Path(__file__),W/'A0011_3330_low_normal.py',W/'A0010_Qinner.py',W/'A0010_Qtoric.py',W/'A0011-3330-normal-unit.json']
    sig={p.name:digest(p) for p in src};q=read(fp) if fp.exists() else dict(inputs=sig,values={});assert sig==q['inputs']
    from A0010_resume import robust
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(q,separators=(',',':')));robust(tmp,fp)
    for beta in (1,-2):
        total=low.Q(0)
        for i in (0,1,2,4,5,6):
            k=f'{beta}/{i}'
            if k not in q['values']:
                vals,d=run(i,beta);q['values'][k]=dict(parts=vals,leading_monomials=d);save();print(k,vals,flush=True)
            total+=sum(map(low.Q,q['values'][k]['parts']))
        if beta==1:first=total
        else:assert first==total,(first,total)
    q['low_first_GX_inner']=str(first);save()
if __name__=='__main__':main()
