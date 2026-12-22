"""A single partly collinear flag for the exact 3210 annihilator.
Only the D,B soft pair has vanishing spinor bracket. Its physical mass
is exactly linear in epsilon, so its constant return is the first
epsilon derivative of the regular numerator. No singular inverse occurs."""
from A0010_Qcompact import Subring,Ring,R,transpose,evalcut,controls,W,init
from A0010_Qgeom import Exact
from A0010_rank_batch import XI,DIRS
from A0010_residual import flags
from A0010_chart import install
from flint import fmpq_mpoly_ctx
from itertools import combinations
from functools import cache
from fractions import Fraction as Fr
from math import prod
from time import perf_counter
import A0010_modcut as cut
import inspect,numpy as np,json,sys
BASE=((1,3),(1,4),(5,-3),(1,3));DELTA=(0,1)
# Retain the common physical numerator and the true external mass
# individually. All other physical chart and conservation checks agree
# literally with the constraint-solving frame used in the regular return.
original=inspect.getsource(cut.frame)
a='if not F.h(m) or not F.h(slope):';b='raw@dest))\n    return L,R,row,-(v@O@c)**2/m,s'
assert original.count(a)==original.count(b)==1
src=original.replace(a,'if not F.h(slope):').replace(b,'raw@dest))\n    return L,R,row,-(v@O@c)**2,s,m')
ns=dict(cut.__dict__);exec(compile(src,'<physical numerator frame>','exec'),ns);numerator_frame=ns['frame']
class Extended(Exact):
    full=None
    @staticmethod
    def setring(shape):
        R.D=Extended.full if Extended.full is not None else tuple(shape)+(0,)
    @staticmethod
    def var(i):
        return R.variable(*(int(k==i) for k in range(5))) if R.D[i] else R.const(0)
class K5(Subring):
    def __init__(self,shape):
        self.shape=tuple(shape);self.active=[i for i,v in enumerate(shape) if v];self.caps=tuple(shape[i] for i in self.active);self.n=len(self.active)
        self.ctx=fmpq_mpoly_ctx.get(tuple('tuvwe'[i] for i in self.active)+tuple('y'+str(i) for i in range(6)))
        self.zero=self.ctx.constant(0);self.one=self.ctx.constant(1);self.g=self.ctx.gens();self.y=self.g[self.n:]
        self.kill=[x**(c+1) for x,c in zip(self.g,self.caps)]
def geometry(j,i,th,d,constant=False):
    exceptional={j,i}=={3,6};alpha={3:3,4:0,5:1,6:2}
    true=(2,)+tuple(alpha[k]+3*int(k==i) for k in range(3,7) if k!=j)+(int(exceptional),)
    Extended.full=(0,0,0,0,int(exceptional)) if constant else true
    R.D=Extended.full;rs=list(BASE)
    if exceptional:
        e=R.variable(0,0,0,0,1);rs[-1]=tuple(q+e*h for q,h in zip(BASE[-1],DELTA))
    ns.update(F=Extended,alpha=alpha)
    L,B,r,p,s,m=numerator_frame(j,i,4,th,XI,rs,d)
    if exceptional:
        coords=R.coords(R.D);idx=coords.index((0,0,0,0,1));v=R.const(m).v
        assert v[idx] and all(not y for k,y in enumerate(v) if k!=idx)
        p=p/v[idx]
    else:
        assert R.h(m);p=p/R.const(m)
    return L,B,r,p,s,exceptional
@cache
def direction(j,th):
    for d in DIRS:
        try:
            for i in range(7):
                if i==j:continue
                _,_,r,_,_,_=geometry(j,i,th,d,True)
                _,p=R.reduce(np.array([r(k,int(k==2)) for k in range(3)],dtype=object),5)
                if len(p)!=3:raise ValueError('hard contraction')
        except (ValueError,StopIteration,ZeroDivisionError,AssertionError):continue
        return d
    return None
def state(j,i,L,B,r,pre,s,shape):
    K=K5(shape);st=perf_counter();D=transpose(K,j,i,r,s,pre);t1=perf_counter()
    ex=[k for tab in D for k in tab]
    if not ex:return ['0']*9,[round(t1-st,2),0]
    box=[0]*5
    for a,k in enumerate(K.active):box[k]=int(max(q[a] for q in ex))
    U=K5(box);ix=[K.active.index(q) for q in U.active]
    ws=[{tuple(k[a] for a in ix)+k[K.n:]:v for k,v in t.items()} for t in D]
    v,_=evalcut(U,L,B,ws);return list(map(str,v)),[round(t1-st,2),round(perf_counter()-t1,2)]
def check():
    controls();assert flags(BASE)==[-3920,-3920,-3920,0]
    hard=((1,0),(0,1),(-1,-1));all_=hard+BASE
    bad=[(i,j) for i,j in combinations(range(7),2) if all_[i][0]*all_[j][1]==all_[i][1]*all_[j][0]];assert bad==[(3,6)]
    charts={}
    for j in range(3,7):
        k=4 if j==3 else j-3;pa=k%2;ok=[]
        for th in range(pa,9):
            d=direction(j,th)
            if d is not None:ok.append([th,d])
            if len(ok)==3-pa:break
        assert len(ok)==3-pa,(j,ok)
        charts[str(j)]=ok
    return dict(flag=BASE,linear_values=flags(BASE),sole_dotted_collision=bad,regularizing_velocity=DELTA,common_angular_charts=charts)
if __name__=='__main__':print(json.dumps(check(),indent=2))

