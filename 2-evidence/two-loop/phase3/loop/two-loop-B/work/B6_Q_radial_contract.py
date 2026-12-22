"""Filtered exact exchange numerator with one common mass prefactor per partition."""
from B6_Q_filtered_poles import J,X,wordminors,triplets,star,cut,FLAGS,XI,np,AB,W,total,delta,af,fmpq
from B6_simple_gauge import simple
from itertools import combinations,accumulate
from functools import cache
from math import prod
import json,sys

GUARD=0x80808080
def key(e):
    assert all(0<=x<64 for x in e)
    return sum(int(x)<<(8*i) for i,x in enumerate(e))
def fits(e,cap):return ((cap+GUARD-e)&GUARD)==GUARD
def clipped(cap,high):return min(cap,(max(-1,high)+1)*(1<<24)-1)
def capkey(cap,high):
    return key((*cap[:-1],min(cap[-1],max(0,high))))
def add(out,a,scale=1):
    for k,v in a.items():out[k]=out.get(k,0)+v*scale
def clean(a):return {e:v for e,v in a.items() if v}
def product_cap(p,q,cap):
    z={}
    for e,a in p.items():
        for f,b in q.items():
            k=e+f
            if fits(k,cap):z[k]=z.get(k,0)+a*b
    return clean(z)
def order(p,depth):return min((e>>24 for e in p),default=depth+1)
def factors(fs,cap,depth):
    ords=[order(a,depth) for a in fs]
    if sum(ords)>cap[-1]:return {}
    # Process small factors first and leave room for every factor still needed.
    ordered=sorted(zip(ords,fs),key=lambda row:len(row[1]))
    suffix=sum(ords);z={0:1}
    for val,f in ordered:
        suffix-=val
        z=product_cap(z,f,capkey(cap,cap[-1]-suffix))
        if not z:break
    return z
def radial(j,i,th,fi,direct,K,ordering,depth):
    import B6_exact_pull as ep
    names=[(r,n+str(j-3)) for r in (0,1) for n in ('psi','lowgrav' if j==3 else 'grav')]
    channels=[]
    for r,n in names:
        den=ep.DOC[r]['denominators'][n]
        channels.append([(tuple((int(k)>>(8*f))&255 for f in range(4)),fmpq(v,den)) for k,v in ep.DOC[r]['channels'][n][2].items()])
    words=sorted({u for c in channels for q,v in c for u in q});wi={w:h for h,w in enumerate(words)}
    channels=[[(tuple(wi[x] for x in q),v) for q,v in row] for row in channels]
    loc=[k for k in range(3,7) if k!=j];oo=[k for k in ordering if k!=j];ix=[0,*[1+loc.index(k) for k in oo]]
    old=[i]+[k for k in range(7) if k not in (i,j)]
    alpha=[3-K[k-3]+3*int(i==k) for k in oo]
    tris=list(combinations(range(6),3))
    out=np.array([[fmpq(0),fmpq(0)] for h in range(2)],dtype=object)
    with simple(),total(depth):
        L,R,rf,pre,s=cut.frame(j,i,4,th,XI,FLAGS[fi],direct)
        Z,dw,fac=wordminors(j,i,rf,s,words,2)
        V,dv=triplets(L,R);afac,df=X.pack(np.array([J.const(fac)],dtype=object))
        keys=[key(tuple(accumulate(v[k] for k in ix))) for v in J.coords]
        def sparse(data,den=1):
            return {e:fmpq(v)/den for e,v in zip(keys,data) if v and (e&255)<=2}
        mass={k:sparse(J.const(cut.mass(L[:,2*k[0]:2*k[0]+2],L[:,2*k[1]:2*k[1]+2])).v) for k in combinations(range(6),2)}
        pr=sparse((-J.const(pre)/4).v)
        @cache
        def yy(k,o):
            x=star(V[:,k]) if o else V[:,k]
            p=X.mul(X.mul(Z,x[:,None,:]).sum(axis=2),afac)
            return [sparse(v,dw*dv*df) for v in p.T]
        for index,A in enumerate(tris[:10]):
            B=tuple(n for n in range(6) if n not in A)
            sides=[[mass[x] for x in combinations(T,2)] for T in (A,B)]
            m={};m2={}
            for p in sides[0]:add(m,p)
            for p in sides[1]:add(m2,p)
            m=clean(m);assert m==clean(m2)
            d=tuple(accumulate((0,*delta(A,old,oo))));dk=key(d);md=d[-1]
            assert m.get(dk) and all(fits(dk,e) for e in m)
            pieces=[]
            for zs in sides:
                pieces.append((2,[pr,*zs]))
                pieces.extend([(-1,[pr,m,x,y]) for x,y in combinations(zs,2)])
            def bounds(fs):
                v=[order(p,depth) for p in fs];lo=sum(v)
                return lo,lo+depth+1-max(v)
            pm=[bounds(fs) for _,fs in pieces]
            plow=min(lo for lo,err in pm);perr=min(err for lo,err in pm)
            for r,tests in enumerate(channels):
                tc=tuple(accumulate((1+r%2,*alpha)));cap=tuple(x+y for x,y in zip(tc,d));target=cap[-1]
                plans=[];ylow=1000;yerr=1000
                for k in (index,tris.index(B)):
                    for o in (0,1):
                        ys=yy(k,o);vs=[order(p,depth) for p in ys]
                        for ids,c in tests:
                            w=[vs[u] for u in ids];lo=sum(w);ylow=min(ylow,lo);yerr=min(yerr,lo+depth+1-max(w))
                            if lo+plow<=target:plans.append((ys,ids,c))
                if plow+ylow>target:continue
                if perr+ylow<=target or yerr+plow<=target:return None
                pref={}
                for sg,fs in pieces:
                    add(pref,factors(fs,(*cap[:-1],target-ylow),depth),sg)
                pref=clean(pref)
                if not pref:continue
                pf=min(e>>24 for e in pref)
                if pf+ylow+depth+1-2*md<=tc[-1]:return None
                terms={}
                subcap=(*cap[:-1],target-pf)
                for ys,ids,c in plans:
                    add(terms,factors([ys[q] for q in ids],subcap,depth),c)
                num=product_cap(pref,clean(terms),key(cap))
                if not num:continue
                floor=min(e>>24 for e in num)
                shifts=[(e-dk,v) for e,v in m.items() if e!=dk]
                @cache
                def divide(e):
                    if e>>24<floor:return fmpq(0)
                    z=num.get(e,0)
                    for h,v in shifts:
                        if fits(h,e):z-=v*divide(e-h)
                    return fmpq(z)/m[dk]
                out[r//2,r%2]+=divide(key(cap))
    return out.tolist()
def pick(j,i,th,fi,direct,ordering=(3,4,5,6)):
    K=tuple(3-cut.alpha[k] for k in range(3,7))
    for depth in range(3,10):
        z=radial(j,i,th,fi,direct,K,ordering,depth)
        print('exact radial depth',j,th,i,depth,z is not None,flush=True)
        if z is not None:return z
    from B6_Q_pole import pick as full
    with simple():return full(j,i,th,fi,direct,ordering)
if __name__=='__main__':
    import B6_exact_pull as ep
    ep.DOC=json.loads((W/'B6-3111-coherent.json').read_bytes());K=(1,3,1,1);cut.alpha={k+3:3-v for k,v in enumerate(K)}
    j,i,th=map(int,sys.argv[1:4]);q=pick(j,i,th,0,af.shortlist(j,th,0))
    past=json.loads((W/'B6-3111-Q-poles-0.json').read_bytes())['values'].get(f'{j}/{th}/{i}')
    if past:assert q==[[fmpq(v) for v in row] for row in past['values']]
    print(q,flush=True)

