"""Exact rectangular analytic spin frames and sparse FLINT Taylor
polynomials for selected stationary-source evaluations. All truncations
are polynomial remainders on a monomial ideal over the rationals."""
from A0010_full_lower import R,det3 as solve3
import A0010_modcut as cut
from A0010_modjet import dar as mod_dar
from A0010_rank_batch import XI,FLAGS
from types import FunctionType
from fractions import Fraction as Rat
from flint import fmpq_mpoly_ctx,fmpq
from functools import cache
from itertools import combinations
import numpy as np
class Exact:
    const=staticmethod(R.const);h=staticmethod(R.h);solve3=staticmethod(solve3)
    dar=staticmethod(FunctionType(mod_dar.__code__,dict(np=np,reduce=R.reduce,h=R.h,const=R.const,combinations=combinations)))
    @staticmethod
    def setring(shape):R.D=tuple(shape)
    @staticmethod
    def var(i):return R.variable(*[int(j==i) for j in range(4)]) if R.D[i] else R.const(0)
def frame(j,i,spin,th,fi,d,alpha):
    old=cut.F,cut.alpha
    try:
        cut.F=Exact;cut.alpha=alpha
        L,B,rf,pre,s=cut.frame(j,i,spin,th,XI,FLAGS[fi],d)
        # The returned row closure calls no jet namespace method after its
        # physical spin-frame matrices have been formed.
        return L,B,rf,pre,s
    finally:cut.F,cut.alpha=old
class Ring:
    def __init__(self,shape):
        self.shape=tuple(shape);self.active=[i for i,v in enumerate(shape) if v]
        self.caps=tuple(shape[i] for i in self.active)
        self.n=len(self.active)
        self.ctx=fmpq_mpoly_ctx.get(tuple('tuvw'[i] for i in self.active)+tuple('y'+str(i) for i in range(6)))
        self.zero=self.ctx.constant(0);self.one=self.ctx.constant(1)
        self.g=self.ctx.gens();self.y=self.g[self.n:]
        self.kill=[x**(c+1) for x,c in zip(self.g,self.caps)]
    def convert(self,v):
        if not isinstance(v,R.Q):return self.ctx.constant(fmpq(int(v.numerator),int(v.denominator)))
        return self.ctx.from_dict({tuple(c[i] for i in self.active)+(0,)*6:fmpq(x) for c,x in zip(R.coords(R.D),v.v) if x})
    def trim(self,p):
        if not p:return self.zero
        for g,c,k in zip(p.degrees()[:self.n],self.caps,self.kill):
            if g>c:p=p%k
        return p
    def mul(self,a,b):return self.trim(a*b) if a and b else self.zero
    def product(self,ls):
        z=self.one
        for x in ls:
            z=self.mul(z,x)
            if not z:break
        return z
    def determinants(self,M):
        @cache
        def det(rows,cols):
            if not rows:return self.one
            n=len(rows);i=rows[-1]
            return sum(((-1)**(n-1-h)*self.mul(M[i,j],det(rows[:-1],cols[:h]+cols[h+1:])) for h,j in enumerate(cols) if M[i,j]),self.zero)
        return det
def oneleg_weights(j):
    from A0010_3210_normal import trans,local,mod
    from A0010_3210_transpose import specs,H
    from A0010_top3330 import top_rows
    from collections import Counter
    if j==3:
        return {b:[(tuple((int(k)>>(8*f))&255 for f in range(4)),Rat(v)) for k,v in a] for b1,a in top_rows()[0].items() for b in [int(b1)]}
    # operator() is the exact n=5 to n=7 one-normal raising matrix. Its
    # last factor includes a separately documented scalar and a 7-wave
    # shuffle, so construct the unshuffled local one-leg block directly.
    from A0010_3210_normal import layer,realmaps
    cs,cols,a,b,ds=layer(5);D=realmaps(5,'raise')
    re=a.T@D@a+b.T@D@b;assert not np.any(a.T@D@b-b.T@D@a)
    for i in range(len(cs)):
        for k in range(len(cs)):re[i,k]=Rat(re[i,k],2**((ds[i]+ds[k])//2))
    cs7=layer(7)[0];U=np.zeros((len(cs7),len(cs)),dtype=object)
    for i,q in enumerate(cs):
        for f,v in enumerate(q):
            if v==1:
                r=list(q);r[f]=2;U[cs7.index(tuple(r)),i]+=1
    re=U@re*Rat(-1,3);cod=lambda q:sum(x<<(2*f) for f,x in enumerate(q))
    lut={cod(q):[(r,re[h,i]) for h,r in enumerate(cs7) if re[h,i]] for i,q in enumerate(cs)}
    lm=local(5,'raise')
    assert all([(cod(r),mod(v)) for r,v in rs]==lm[k] for k,rs in lut.items())
    mark=j-3;A=[specs(63,f).T for f in range(4)]
    ns=[0]*3;pack=0;sg=1
    for f,arr in enumerate(A):
        shape=[1]*4;shape[f]=-1
        p,s,*ds0=[col.reshape(shape) for col in arr.T]
        ns=[x+y for x,y in zip(ns,ds0)];pack=pack+(p<<(8*f));sg=sg*s
    ok=ns[mark-1]==3
    for g in range(3):
        if g!=mark-1:ok=ok&(ns[g]<=2)
    out=Counter()
    for k,v in zip(pack[ok],(-3*H[sum(ns)]*sg)[ok]):
        k=int(k);v=int(v)
        q=tuple((k>>(8*f+2*mark))&3 for f in range(4))
        for r,s in lut[cod(q)]:
            dx=tuple((a^b).bit_count()&1 for a,b in zip(q,r));mask,sign=trans(mark,dx)
            delta=sum((a^b)<<(8*f+2*mark) for f,(a,b) in enumerate(zip(q,r)))
            words=tuple(sorted(((k^delta)>>(8*f)&255) for f in range(4)))
            out[words]+=v*s*(-1)**(sign+(k&mask).bit_count())
    out={b:[(w,v) for w,v in out.items() if v and w[0].bit_count()==b+2] for b in range(5)}
    for b,r in out.items():
        check={sum(x<<(8*f) for f,x in enumerate(w)):mod(v) for w,v in r}
        assert check==dict(top_rows()[mark][str(b)]),(b,j)
    return out
oneleg_weights=cache(oneleg_weights)

