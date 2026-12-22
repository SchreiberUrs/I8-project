"""Supported pure-quadric scalar rows in the four-soft sector selected by the Bose line."""
from collections import Counter
from functools import cache
from itertools import combinations,product,permutations
from B5_mixed_soft_plane import bott_table
def single(k,alpha):
    nu2=2*k-6+3*alpha
    keys=Counter()
    def add(kind,m2,Pw2,Psu,B,det2,v=1):
        if Psu!=alpha or 2*m2-Pw2!=2*nu2:return
        keys[kind,m2,tuple(2*x-det2 for x in B)]+=v
    for d in range(2,16):
        for t in range(d+1):
            n=d-t
            # det(A) [Sym^d(A*) tensor A* - Sym^(d+1)(A*)].
            for h in [t+1]+([t-1] if t else []):
                add('B',2*d-2,2*(1-t),h,(n,0,0),2)
            add('B',2*d-2,2*(2-t),t,(n+1,0,0),2)
            if n:add('B',2*d-2,2*(2-t),t,(n,1,0),2)
            # The B trace cancels the affine sym^(d-1) injection.
            for h in [t+1]+([t-1] if t else []):
                add('F',2*d-1,2*(2-t),h,(n,0,0),1)
            add('F',2*d-1,2*(1-t),t,(n,0,-1),1)
        for t in range(d+2):add('B',2*d-2,2*(2-t),t,(d+1-t,0,0),2,-1)
    for d,kind in ((3,'X'),(4,'Y')):
        for t in (0,1,2):
            n=d-t
            if 0<=n<=3:add(kind,2,2*t,int(t==1),(0,)*(3-n)+(-1,)*n,0)
    assert all(v>=0 for v in keys.values())
    return [(name,m,w,v) for (name,m,w),v in keys.items() if v]
@cache
def char(w):
    a,b,c=w
    z=Counter()
    for x in range(b,a+1,2):
        for y in range(c,b+1,2):
            for t in range(y,x+1,2):
                z[t,x+y-t,a+b+c-x-y]+=1
    return z
@cache
def multiplicity(ws,req):
    z={(0,0,0):1}
    for w in ws:
        y=Counter()
        for a,n in z.items():
            for b,m in char(w).items():y[tuple(i+j for i,j in zip(a,b))]+=n*m
        z=y
    rho=(4,2,0);s=0
    for v in permutations(rho):
        u=tuple(a+b-c for a,b,c in zip(req,rho,v))
        s+=(-1)**sum(i<j for h,i in enumerate(v) for j in v[h+1:])*z.get(u,0)
    assert s>=0
    return s
def run(t,k=(2,2,1,1),alpha=(2,1,2,2),detail=False):
    w=[a+b-3 for a,b in zip(k,alpha)]
    assert sum(k)%3==0
    base_t=20+2*sum(w)-2*sum(k)//3
    fac=[single(*a) for a in zip(k,alpha)];r=Counter();ids=Counter()
    for i,delta,mu in bott_table():
        g=t-1-i
        for word in product(*fac):
            kinds,mus,ws,cs=zip(*word)
            if sum(mus)!=base_t+g:continue
            x=kinds.count('X');y=kinds.count('Y')
            b3=delta+x+2*y-9-3*(t-1)
            if b3<0 or b3%3:continue
            b=b3//3;tw=g+2*b+2
            req=tuple(a-r-tw for a,r in zip(mu,(5,3,1)))
            n=multiplicity(tuple(sorted(ws)),req)
            for c in cs:n*=c
            if n:
                r[i,b]+=n;ids[(i,b,''.join(kinds))]+=n
                if detail:print(i,b,kinds,mus,ws,req,n)
    print('total',t,'terms',sum(r.values()),'rows',dict(sorted(r.items())),flush=True)
    return r,ids
if __name__=='__main__':
    for k,a in ((2,2),(2,1),(1,2)):print('slot',k,a,single(k,a))
    for t in (0,1,2):run(t)

