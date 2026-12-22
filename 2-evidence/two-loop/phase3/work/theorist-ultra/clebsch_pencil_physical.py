"""Exact physical field, Euler, and genuine plane/contact tests of the nonreal projector-pole rule."""
from orientation_exchange_plane import positive,upper_pull,rotmom,chart,lift_cov,ct,hc,G,sums,fields
from charged_killing_born import wedge,stress,cs,dot,clean
from mixed_nine_symbol import ivec,ip,onevec,pad,ev
from clebsch_principal_pencil import RHO,H
from clebsch_pencil_dual import test as dual
from functools import cache
from fractions import Fraction as Q
from itertools import product
from random import Random
from math import prod
import json
data=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes())
rr,theta,V,U,_=chart(data)
ZERO=(0,)*11
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sc(n,a):return tuple(n*x for x in a)
@cache
def at(z,j,o=0):
    a=(Q(1,21),0,0,0);sg=(-1)**(j//2);bb=(Q(-sg,6),0,Q(-sg,6),0)
    target=rr[j//2];eta=add(target,sc(z,rr[1-j//2]))
    nor1=pad((*sc(Q(1,2),H),1));nor2=add(ev(9),pad(sc(-Q(1,1+z*z),add(a,sc(z,bb)))))
    kb0=hc.geom()[8+o];ks0=hc.geom()[9-o]
    kb=rotmom(kb0,eta);ks=rotmom(ks0,eta)
    assert dot(nor1,nor1)==dot(nor2,nor2)==0 and dot(nor1,nor2)==1
    for p in (kb,ks):
        assert dot(p,nor1)==dot(p,nor2)==dot(p,p)==0
    cb=positive(o,U[j],eta)
    c=ct.exterior({1<<i:x for i,x in enumerate(V[j]) if x},ct.exterior(lift_cov(ks0,theta[j//2]),lift_cov(ks0,target)))
    cy=upper_pull(sums((-Q(1,8),c)),eta)
    assert not ivec(kb,cb) and not ivec(ks,cy)
    return kb,ks,cb,cy,nor1,nor2
def dwt(i):return 1 if i<4 else -1 if 5<=i<9 else 0
def mixed(z,j,o):
    k,l,C,Y,u,v=at(z,j,o);F=wedge(k,C);J=wedge(l,Y)
    h=stress(F,J);t=sum(h.get((i,hc.r.dual(i)),0) for i in range(11))/Q(9)
    h=clean({(i,j):h.get((i,j),0)-int(i==hc.r.dual(j))*t for i in range(11) for j in range(11)})
    cc=cs(F,J)
    assert all(dwt(i)+dwt(j)>-2 for i,j in h)
    assert all(sum(dwt(i) for i in range(11) if m>>i&1)>-2 for m in cc)
    return bool(h),bool(cc)
def pair2(J,x,y):return ivec(y,ivec(x,J)).get(0,0)
def hr(H,x,y):
    return sum(c*x[hc.r.dual(i)]*y[hc.r.dual(j)] for (i,j),c in H.items())
def pick(t,i):
    g,_=data['support'][i];table=data['occupation_tables'][str(g)][t];wave=list(fields(data,i))
    return [(pad(h),C) for (h,C),num in zip(wave,(v for row in table for v in row)) for k in range(num)]
def fixture(rng,ensemble,itable,j,mode):
    W=pick(itable,ensemble);rng.shuffle(W);hs,cs0=zip(*W)
    if mode==9:
        merged=hs[-1],cs0[-1];hs,cs0=hs[:-1],cs0[:-1]
    idh=lambda:hs[rng.randrange(len(hs))]
    def base(z):
        k,l,B,Y,u,v=at(z,j)
        Js=[ivec(k if mode==10 else l,C) for C in cs0]
        return k,l,B,Y,u,v,Js
    frozen=base(Q(0))[-1]
    # Choose nonzero individual factors on the supplied physical table.
    def pair(J):
        for _ in range(60):
            a,b=idh(),idh()
            if pair2(J,a,b):return a,b
        raise ValueError
    pairs=[pair(J) for J in frozen[:5 if mode==10 else 4]]
    weaks=[(x,y) for x in hs for y in hs if ivec(y,ivec(x,base(Q(0))[3]))]
    if not weaks:raise ValueError
    w,x=rng.choice(weaks);ra,rb,rc=idh(),idh(),idh()
    def read(z):
        k,l,B,Y,u,v,J=base(z);vec=onevec(ivec(x,ivec(w,Y)))
        m=prod(pair2(q,a,b) for q,(a,b) in zip(J,pairs))
        I,J2,K0=J[-3:]
        cv=lambda f,g:onevec(ivec(g,f))
        if mode==10:
            def term(y,t):
                C1=cv(I,y);C2=cv(J2,t);C3=cv(K0,vec)
                return ivec(C3,ivec(C2,ivec(C1,B))).get(0,0)
            return m*(term(u,v)+term(v,u))
        h0,f0=merged;fk=wedge(k,B);fi=wedge(h0,f0);th=stress(fk,fi)
        tr=sum(th.get((i,hc.r.dual(i)),0) for i in range(11))/Q(9)
        hh={(i,n):-(th.get((i,n),0)-int(i==hc.r.dual(n))*tr) for i in range(11) for n in range(11)}
        m*=pair2(K0,vec,rc)
        ambient=m*hr(hh,cv(I,ra),cv(J2,rb))
        angular=m*dot(l,ra)*(hr(hh,cv(I,u),cv(J2,v))+hr(hh,cv(I,v),cv(J2,u)))
        return ambient,angular,2*dot(k,h0)
    return read
def run():
    rng=Random(682723);counts=[mixed(Q(num,den),j,o) for num,den in ((0,1),(1,1),(-7,4),(19,3)) for j,o in product(range(4),range(2))]
    results={};cases=0
    for mode in (10,9):
        for attempt in range(450):
            i=rng.choice((0,37,124,184,213));g,_=data['support'][i];tab=rng.randrange(len(data['occupation_tables'][str(g)]));j=rng.randrange(4)
            try:f=fixture(rng,i,tab,j,mode)
            except ValueError:continue
            cases+=1
            if mode==10:
                q0=f(0)
                if not q0:continue
                nodes=[1,2];W=dual([],nodes,1);got=sum(w*f(t) for w,t in zip(W,nodes))
                assert got==q0
                for t in (-3,3,4):
                    assert f(t)*(1+t*t)==q0+t*(2*f(1)-q0)
                results[mode]=dict(ensemble=i,table=tab,axis=j,attempt=attempt,target=str(q0),returned=str(got))
                break
            A,P,c=f(0);_,_,cd=f(1);pole=-Q(c,cd-c)
            if not A or not P:continue
            Ap,Pp,mu=f(pole);assert mu==0
            if P==Pp or not Pp:continue
            nodes=[x for x in (1,2,3,4,5) if x!=pole][:3];weights=dual([pole],nodes,1)
            val=[f(t) for t in nodes];ar=sum(w*a/m for w,(a,p,m) in zip(weights,val));pr=sum(w*p/m for w,(a,p,m) in zip(weights,val))
            assert ar==0 and A==Ap and pr==(P-Pp)/c
            results[mode]=dict(ensemble=i,table=tab,axis=j,attempt=attempt,rational_mass_pole=str(pole),raw_ambient=str(A/c),projected_ambient=str(ar),raw_plane=str(P/c),cleared_pole_numerator=str(Pp),projected_plane=str(pr))
            break
        assert mode in results,(mode,cases)
    print('full mixed Euler residual and transversality',len(counts),'nonzero stresses',sum(a for a,b in counts),'CS',sum(b for a,b in counts));print(json.dumps(results,indent=2))
if __name__=='__main__':run()


