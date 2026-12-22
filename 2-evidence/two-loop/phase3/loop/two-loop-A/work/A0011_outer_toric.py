"""Exact canonical-chamber 4+5 wall using explicit toric monomial denominators.
Both the GX R4/D6R4 and the Einstein/quintic extreme sewings use this frame."""
from A0011_outer_velocity import br,rays,central,words,walls
from A0011_mhv_reference import body
from B6_gx_wallfive import data as five
from A0010_ordered import cumul
import A0010_Qtoric as F
from flint import fmpq_mat
from itertools import combinations
from math import prod
from functools import cache
from fractions import Fraction as Q
import json,sys
O=(0,0,0);T=(0,0,1)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mon(a):return F.Q(F.ctx.term(1,(*a,0)))
def unit(a):return f(a)
class Laurent:
    def __init__(self,v,p=O):self.v=F.const(v);self.p=p
    def __neg__(self):return Laurent(-self.v,self.p)
    def __add__(self,b):
        b=f(b);k=tuple(map(min,zip(self.p,b.p)))
        return Laurent(self.v*mon(sub(self.p,k))+b.v*mon(sub(b.p,k)),k)
    __radd__=__add__
    def __sub__(self,b):return self+-f(b)
    def __rsub__(self,b):return f(b)+-self
    def __mul__(self,b):
        b=f(b);return Laurent(self.v*b.v,add(self.p,b.p))
    __rmul__=__mul__
    def inv(self):
        assert F.h(self.v),('nonunit',self.p)
        return Laurent(1/self.v,sub(O,self.p))
    def __truediv__(self,b):return self*f(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,n):
        if n<0:return self.inv()**-n
        return Laurent(self.v**n,tuple(n*z for z in self.p))
def f(v):return v if isinstance(v,Laurent) else Laurent(v)
def expr(A,j,alpha,rs,seed='GX'):
    A=tuple(A);other=[k for k in range(3,7) if k!=j];tau=mon(T)
    hard=sorted(set(A)&{0,1,2});n=len(hard);assert n in (1,2)
    hp=hard[0] if n==1 else next(k for k in (0,1,2) if k not in hard);sg=1 if n==1 else -1
    group=[k for k in range(3,7) if (k in A)==(n==1)]
    assert j==max(group);dom=max(set(group)-{j})
    powers={k:tuple(int(q>=i) for q in range(3)) for i,k in enumerate(other)};powers[j]=powers[dom];sd=mon(powers[j])
    rs=dict(zip(range(3,7),rs));xi={k:F.const(q) for k,q in enumerate(central.XI,3)};xi[3]+=F.Q(F.G[3])
    base=((1,0),(0,1),(-1,-1));ell={k:(v,F.const(1)) for k,v in xi.items()}
    def geom(Z):
        unit={k:Z if k==j else F.const(1) for k in rs}
        sc={k:mon(powers[k])*v for k,v in unit.items()};st={k:mon(sub(powers[k],T))*v for k,v in unit.items()}
        ht=[[F.const(x)-sum(sc[k]*rs[k][q] for k in rs)/3 for q,x in enumerate(row)] for row in base]
        sl=[[None,None] for h in base]
        for q in (0,1):
            X,Y=[sum(st[k]*(int(q==0)-ell[k][q])*rs[k][a] for k in rs) for a in (0,1)]
            for h,c in zip(sl,((2*X-Y)/3,(2*Y-X)/3,-(X+Y)/3)):h[q]=c
        l={**ell,**{h:(1+tau*p[0],tau*p[1]) for h,p in enumerate(sl)}}
        g={k:mon(sub(powers[k],powers[j]))*unit[k] for k in group}
        return unit,sc,st,ht,sl,l,g
    def normalized(Z):
        unit,sc,st,ht,sl,l,g=geom(Z)
        v=sum(g[k]*br(l[hp],l[k])*br(rs[k],ht[hp]) for k in group)
        return v+sum(g[k]*sc[h]*br(l[k],l[h])*br(rs[h],rs[k]) for k,h in combinations(group,2))
    ns=(0,1,-1,2);iv=fmpq_mat([[z**h for h in range(4)] for z in ns]).inv()
    ys=[normalized(F.const(z)) for z in ns];C=[sum((v*iv[h,k] for k,v in enumerate(ys)),F.const(0)) for h in range(4)]
    assert not F.h(C[2]) and not F.h(C[3]) and F.h(C[1])
    def val(z):return C[0]+z*(C[1]+z*(C[2]+z*C[3]))
    def der(z):return C[1]+z*(2*C[2]+3*z*C[3])
    Z=F.const(-F.h(C[0])/F.h(C[1]));assert F.h(Z)
    for _ in range(8):
        v=val(Z)
        if not v:break
        Z-=v/der(Z)
    assert not normalized(Z);slope=der(Z);assert F.h(slope)
    unit,sc,st,ht,sl,l,g=geom(Z)
    # On the complementary one-hard description q_x = sign*(l_hx t_h+sum xi s r).
    ht={**{k:t for k,t in enumerate(ht)},**rs}
    ht[7]=tuple(sg*(l[hp][0]*ht[hp][b]+sum(ell[k][0]*sc[k]*rs[k][b] for k in group)) for b in (0,1))
    ix=next(a for a in (0,1) if F.h(ht[7][a]))
    hit=sg*(sl[hp][1]*ht[hp][ix]+sum(st[k]*rs[k][ix] for k in group))/ht[7][ix]
    sl={**dict(enumerate(sl)),7:(F.const(0),hit)};l[7]=(F.const(1),tau*hit)
    @cache
    def lb(i,k):
        if i in sl and k in sl:
            return Laurent(sl[k][1]-sl[i][1]+tau*br(sl[i],sl[k]),T)
        return f(br(l[i],l[k]))
    @cache
    def db(i,k):
        if i==k:return f(0)
        if {i,k}=={hp,7}:
            a=sg*sum(xi[z]*g[z]*br(ht[hp],rs[z]) for z in group)
            return Laurent(a if i==hp else -a,powers[j])
        p=add(powers.get(i,O),powers.get(k,O));v=unit.get(i,1)*unit.get(k,1)*br(ht[i],ht[k])
        return Laurent(v,p)
    def mass(i,k):return lb(i,k)*db(k,i) if i!=k else f(0)
    i,k=A[:2];a,b=[h for h in A+(7,) if h not in (i,k)]
    quartic=(lb(a,b)/db(i,k))**4
    pi=prod(-mass(A[2],7) if n==2 and i<3 and k<3 else mass(i,k) for i,k in combinations(A,2))
    tail=(7,)+tuple(k for k in range(7) if k not in A);mm=[[mass(i,k) for k in tail] for i in tail]
    if seed=='GX':
        M,S,p,delta=five(mm)
        def pt(seq):
            q=[tail[k] for k in seq];return 1/prod(db(i,j) for i,j in zip(q,q[1:]+q[:1]))
        L=[pt(q) for q in ((0,1,2,4,3),(0,2,1,4,3))];R=[pt(q) for q in ((0,1,2,3,4),(0,2,1,3,4))]
        H=sum(L[i]*S[i][k]*R[k] for i in range(2) for k in range(2))
        G=sum(L[i]*S[i][h]*M[h][k]*R[k] for i in range(2) for h in range(2) for k in range(2))
        scalar=2*quartic*((p/3+pi)*G+delta*H)
    else:
        assert seed=='E';body5=f(0)
        for i,k in combinations(tail,2):
            a,b,c=[h for h in tail if h not in (i,k)]
            body5+=db(i,k)*lb(i,k)**5*(lb(a,b)*lb(b,c)*lb(c,a))**2
        scalar=quartic*body5/pi
    def minor(k):
        ids=(0,1,k);inside=[i in A for i in ids]
        if all(inside) or not any(inside):return None
        v=sum(inside)==1;h=inside.index(v);b,c=[i for a,i in enumerate(ids) if a!=h]
        return (1,-1,1)[h]*(1 if v else -1)*db(b,c)*db(7,ids[h])
    ws=[minor(k) for k in range(3,7)]
    parts=[val*prod(w**d for w,d in zip(ws,p) if d) for p,val in words(0,j-2).items() if all(not d or w is not None for w,d in zip(ws,p))]
    if not parts:return None
    trace=parts[0]
    for w in parts[1:]:trace+=w
    return -scalar*trace/(f(840*slope)*Laurent(Z,powers[j])**(alpha[j-3]+1))
def factor(A,j,alpha,vel,rs=None,seed='GX'):
    F.ctx=F.fmpq_mpoly_ctx.get(('u0','u1','u2','velocity'));F.G=F.ctx.gens();F.zero=F.ctx.constant(0);F.one=F.ctx.constant(1)
    rs=rays() if rs is None else rs
    tar=cumul([alpha[k-3] for k in range(3,7) if k!=j])
    F.ring=F.Box((0,0,0,0));a=expr(A,j,alpha,rs,seed)
    if a is None:return '0'
    cap=sub(tar,a.p)
    if min(cap)<0:return '0'
    F.ring=F.Box((*cap,vel));b=expr(A,j,alpha,rs,seed)
    assert b.p==a.p
    return str(F.pol(b.v)[(*cap,vel)])
if __name__=='__main__':
    j=int(sys.argv[1]);A=tuple(map(int,sys.argv[2]));h=int(sys.argv[3]);print(factor(A,j,(2+h,0,0,1),h))

