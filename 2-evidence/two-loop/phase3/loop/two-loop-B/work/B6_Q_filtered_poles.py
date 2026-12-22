"""Compute ordered GX exchanges over Q from rigorously truncated radial factors."""
from B6_Q_pole import J,X,wordminors,triplets,star,cut,FLAGS,XI,np,AB,W
from B6_pole_degree import total
from B6_ordered_jet import delta
from B6_Q_order import cumul
from B6_exact_pull import af,fmpq
from functools import cache
from itertools import combinations,accumulate,product
from collections import defaultdict
from math import prod
import json,sys

def run(j,i,th,fi,direct,K,order,depth):
    import B6_exact_pull as ep
    names=[(r,n+str(j-3)) for r in (0,1) for n in ('psi','lowgrav' if j==3 else 'grav')]
    channels=[]
    for r,n in names:
        den=ep.DOC[r]['denominators'][n]
        channels.append([(tuple((int(k)>>(8*f))&255 for f in range(4)),fmpq(v,den)) for k,v in ep.DOC[r]['channels'][n][2].items()])
    words=sorted({u for c in channels for q,v in c for u in q});wi={w:h for h,w in enumerate(words)}
    loc=[k for k in range(3,7) if k!=j];oo=[k for k in order if k!=j];ix=[0,*[1+loc.index(k) for k in oo]]
    old=[i]+[k for k in range(7) if k not in (i,j)]
    alpha=[3-K[k-3]+3*int(i==k) for k in oo]
    tris=list(combinations(range(6),3))
    with total(depth):
        L,R,rf,pre,s=cut.frame(j,i,4,th,XI,FLAGS[fi],direct)
        Z,dw,fac=wordminors(j,i,rf,s,words,2)
        V,dv=triplets(L,R);fac=J.const(fac);afac,df=X.pack(np.array([fac],dtype=object))
        exps=[tuple(accumulate(v[k] for k in ix)) for v in J.coords]
        def sparse(data):
            return {e:fmpq(v) for e,v in zip(exps,data) if v and e[0]<=2}
        mass={k:sparse(J.const(cut.mass(L[:,2*k[0]:2*k[0]+2],L[:,2*k[1]:2*k[1]+2])).v) for k in combinations(range(6),2)}
        pr=sparse((-J.const(pre)/4).v)
        @cache
        def yy(k,orientation):
            v=V[:,k];v=star(v) if orientation else v
            a=X.mul(Z,v[:,None,:]).sum(axis=2);a=X.mul(a,afac)
            return [dict((t,x/(dw*dv*df)) for t,x in sparse(u).items()) for u in a.T]
        def add(out,poly,cf=1):
            for e,a in poly.items():out[e]=out.get(e,0)+cf*a
        def clean(p):return {k:v for k,v in p.items() if v}
        def ord0(p):return min((e[-1] for e in p),default=depth+1)
        parts={};uncertain=[]
        for index,A in enumerate(tris[:10]):
            B=tuple(n for n in range(6) if n not in A)
            sides=[[mass[x] for x in combinations(T,2)] for T in (A,B)]
            m={};m2={}
            for p in sides[0]:add(m,p)
            for p in sides[1]:add(m2,p)
            m=clean(m);assert m==clean(m2)
            dd=delta(A,old,oo);d=tuple(accumulate((0,*dd)));md=d[-1]
            assert m.get(d) and all(all(x>=y for x,y in zip(e,d)) for e in m)
            for r,tests in enumerate(channels):
                tc=tuple(accumulate((1+r%2,*alpha)));cap=tuple(x+y for x,y in zip(tc,d))
                def within(a):return all(x<=y for x,y in zip(a,cap))
                def mul(p,q):
                    return product_cap(p,q,cap)
                pieces=[]
                for zs in sides:
                    pieces.append((2,[pr,*zs]))
                    pieces.extend([(-1,[pr,m,x,y]) for x,y in combinations(zs,2)])
                pv=[([ord0(p) for p in fs],sg,fs) for sg,fs in pieces]
                err=1000;floor=1000;plans=[]
                for k in (index,tris.index(B)):
                    for orient in (0,1):
                        y=yy(k,orient);vs=[ord0(p) for p in y]
                        for q,c in tests:
                            ids=[wi[u] for u in q];v=[vs[n] for n in ids]
                            for levels,sg,fs in pv:
                                ns=levels+v;lo=sum(ns);floor=min(floor,lo)
                                # If one factor contains an omitted term, its total
                                # degree is at least depth+1. Products with two
                                # omitted factors satisfy this bound as well.
                                err=min(err,lo+depth+1-max(ns))
                                if lo<=cap[-1]:plans.append((k,orient,tuple(ids),c*sg,id(fs),fs))
                target=tc[-1]
                if err<=cap[-1] or floor+depth+1-2*md<=target:
                    uncertain.append((index,r,err,cap[-1],floor,md));continue
                if not plans:parts[index,r]=fmpq(0);continue
                @cache
                def pair(k,o,a,b):return mul(yy(k,o)[a],yy(k,o)[b])
                pref={};ss=defaultdict(dict)
                for k,o,ids,c,key,fs in plans:
                    if key not in pref:
                        pp=fs[0]
                        for f in fs[1:]:pp=mul(pp,f)
                        pref[key]=pp
                    u,v,a,b=ids;add(ss[key],mul(pair(k,o,u,v),pair(k,o,a,b)),c)
                numerator={}
                for key,u in ss.items():add(numerator,mul(clean(u),pref[key]))
                terms=[(tuple(x-y for x,y in zip(e,d)),v) for e,v in m.items() if e!=d]
                @cache
                def divide(e):
                    if e[-1]<floor:return fmpq(0)
                    z=numerator.get(e,0)
                    for h,v in terms:
                        if all(x>=y for x,y in zip(e,h)):
                            z-=v*divide(tuple(x-y for x,y in zip(e,h)))
                    return fmpq(z)/m[d]
                parts[index,r]=divide(cap)
        if uncertain:return None,uncertain
        out=np.array([sum(parts[k,r] for k in range(10)) for r in range(4)],dtype=object).reshape(2,2).tolist()
        return out,parts

def product_cap(p,q,cap):
    z={}
    for u,c in p.items():
        for v,a in q.items():
            e=tuple(x+y for x,y in zip(u,v))
            if all(x<=y for x,y in zip(e,cap)):z[e]=z.get(e,0)+c*a
    return {k:v for k,v in z.items() if v}

def pick(j,i,th,fi,direct,order,depth=3):
    import B6_exact_pull as ep
    K=tuple(3-ep.cut.alpha[k] for k in range(3,7))
    for e in range(depth,15):
        a,z=run(j,i,th,fi,direct,K,order,e)
        print('radial',j,i,th,e,len(z),flush=True)
        if a is not None:return a
    raise ArithmeticError('radial precision exceeded')

if __name__=='__main__':
    import B6_exact_pull as ep
    ep.DOC=json.loads((W/'B6-3111-coherent.json').read_bytes())
    K=(1,3,1,1);cut.alpha={j+3:3-k for j,k in enumerate(K)}
    j,i,th=map(int,sys.argv[1:4]);fx=0;dr=af.shortlist(j,th,fx)
    print(pick(j,i,th,fx,dr,(3,4,5,6)))

