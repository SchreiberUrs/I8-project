"""Exact raised-low B0 marked source for the extreme-normalized quintic tails.
Keep all three spectator scales until after the lower pair poles are divided."""
from A0011_low_mhv import frames as oldframes,terms,flavour,bases,central,rays,br,mul,add,controls,W
from A0011_mhv_connection import curv
from A0011_mhv_reference import body
from A0010_ordered import cumul
import A0010_Qtoric as F
from types import FunctionType
from functools import cache
from itertools import combinations
from math import prod
from fractions import Fraction as Q
from replay_A0010 import digest
import json,sys
frames=FunctionType(oldframes.__code__,dict(oldframes.__globals__,F=F))
def ex(k):return tuple(int(h>=k) for h in range(4))
def mon(power):return F.Q(F.ctx.term(1,tuple(power)))
def cut(i,beta,ss):
    rs=rays();xi=central.XI;si=ss[i-3] if i>=3 else F.const(1)
    def a(z):
        l,r=frames(ss,rs,xi,z,beta);return br(l[3],l[i])
    m=a(F.const(0));p=a(F.const(1));n=a(F.const(-1));B=(p-n)/2;A=(p+n)/2-m
    assert F.h(B) and not F.h(A)
    z=-m/B
    for _ in range(6):z-=a(z)/(B+2*A*z)
    assert not a(z) and F.h(z)
    l,r=frames(ss,rs,xi,z,beta);k=next(h for h in range(2) if F.h(l[3][h]))
    rho=F.const(l[i][k])/l[3][k]
    assert not any(a-rho*b for a,b in zip(l[i],l[3]))
    keep=[h for h in range(7) if h not in (3,i)]
    unit=(0,)*4;v=[ex(i-3) if i>=3 else unit]+[ex(h-3) if h>=3 else unit for h in keep]
    ratio=mon([a-b for a,b in zip(ex(0),v[0])])
    ht=[add(mul(r[i],rho),mul(r[3],ratio))]+[r[h] for h in keep]
    ll=[l[3]]+[l[h] for h in keep];tt=[mul(q,mon(v0)) for q,v0 in zip(ht,v)]
    assert all(not sum(l[a]*r[b] for l,r in zip(ll,tt)) for a in range(2) for b in range(2))
    H={w:flavour(w,i,rho,keep,tt) for ws,_ in terms() for w in ws}
    trace=sum(prod(H[w] for w in ws)*q for ws,q in terms())
    pre=-si*rho**2*br(r[3],r[i])/(z*(B+2*A*z))
    return ll,tt,ht,v,pre*trace,z
def one(i,beta,ref,margin=0):
    Tar=[cumul((1,0,0,1)),cumul((2,0,0,1))]
    caps=tuple(a+b+margin for a,b in zip(Tar[-1],(0,3,6,6)))
    F.ring=F.Box(caps);ss=[mon(ex(k)) for k in range(4)]
    ll,tt,ht,v,pre,z=cut(i,beta,ss);weights=[pre,pre/z];R=range(6)
    U=[F.const(br(q,ref)) for q in ht];assert all(F.h(q) for q in U)
    u=[a*mon(k) for a,k in zip(U,v)]
    @cache
    def a(i,j):return F.const(br(ht[i],ht[j]))
    @cache
    def b(i,j):return F.const(br(ll[i],ll[j]))
    @cache
    def m(i,j):return F.const(br(tt[i],tt[j]))*b(i,j)
    def value(numer,offset):
        out=[]
        for tar,w in zip(Tar,weights):
            k=tuple(a+b for a,b in zip(tar,offset))
            assert all(a<=b for a,b in zip(k,caps))
            out.append(F.pol(w*numer)[k])
        return out
    P=[F.fmpq(0)]*2;G=P.copy();S=P.copy()
    def acc(row,numer,offset):
        a,b=value(numer,offset);row[0]+=a;row[1]+=b
    for i,j in combinations(R,2):
        labels=[(i,j)]+[(k,) for k in R if k not in (i,j)]
        ss=[[sum(m(a,b) for a in I for b in J) for J in labels] for I in labels]
        r=[add(mul(ll[i],u[i]),mul(ll[j],u[j]))]+[ll[k[0]] for k in labels[1:]]
        numer=b(i,j)*body(r,ss)/(a(i,j)*U[i]**2*U[j]**2)
        acc(P,numer,tuple(3*(aa+bb) for aa,bb in zip(v[i],v[j])))
    for i in R:
        others=[h for h in R if h!=i]
        dg=F.const(0);ds=F.const(0)
        for j,k in combinations(others,2):
            B=b(i,j)*b(i,k)
            dg+=B*u[j]*u[k]*curv(ll,others,j,k)
            ds+=B*(u[k]*curv(ll,others,j,k,(j,i))+u[j]*curv(ll,others,j,k,(k,i)))
        acc(G,dg/U[i]**2,tuple(2*t for t in v[i]));acc(S,ds/U[i],v[i])
    bg=bases(ll)
    H=[value(t,(0,)*4) for t in (-12*bg[1],12*(bg[1]-bg[0]))]
    return dict(pair=list(map(str,P)),metric=list(map(str,G)),spin=list(map(str,S)),E=[str(p-2*g-s) for p,g,s in zip(P,G,S)],H=[list(map(str,row)) for row in H])
if __name__=='__main__':
    controls();i,b=map(int,sys.argv[1:3]);print(json.dumps(one(i,b,(2,-7)),indent=1))

