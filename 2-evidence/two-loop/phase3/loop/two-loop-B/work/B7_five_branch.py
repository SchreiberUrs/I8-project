"""Exact D8 to B4 branching and complete transverse characters of a finite one-leg defect."""
from B7_five_one_mark import *
from itertools import permutations,combinations_with_replacement
from functools import cache
from math import factorial
b0=(0,)*4;pos=[(1,*q) for q in product((-1,1),repeat=3)]
def creps(typ,rank,lim):
    for t in combinations_with_replacement(range(lim%2,lim+1,2),rank):
        z=tuple(reversed(t))
        for a in set((z[-1],-z[-1])) if typ=='D' else (z[-1],):yield (*z[:-1],a)
def dom(t,typ='B'):
    a=sorted(map(abs,t),reverse=True)
    if typ=='D':a[-1]*=(-1)**sum(x<0 for x in t)
    return tuple(a)
@cache
def orb(q,typ):
    # Sign choices on repeated absolute coordinates are handled after multiset permutations.
    a=tuple(sorted(map(abs,q)));sg=prod(-1 if x<0 else 1 for x in q)
    def perms(count,acc):
        if not count:yield acc;return
        for u,n in count.items():
            new=dict(count)
            if n==1:del new[u]
            else:new[u]-=1
            yield from perms(new,(*acc,u))
    out=[]
    for p in perms(Counter(a),()):
        idx=[i for i,x in enumerate(p) if x]
        for s in product((-1,1),repeat=len(idx)):
            if typ=='D' and len(idx)==len(p) and prod(s)!=sg:continue
            z=list(p)
            for i,v in zip(idx,s):z[i]*=v
            out.append(tuple(z))
    return out
def dot(a,b):return sum(i*j for i,j in zip(a,b))
@cache
def chardom(typ,lam):
    r=len(lam);rr=tuple(x+(typ=='B') for x in rho(r));ll=dot(lam,lam);up=tuple(x+y for x,y in zip(lam,rr));mx=dot(up,up);v={}
    roots=[]
    for i in range(r):
        for j in range(i+1,r):
            for s in (-2,2):
                a=[0]*r;a[i]=2;a[j]=s;roots.append(tuple(a))
        if typ=='B':a=[0]*r;a[i]=2;roots.append(tuple(a))
    ts=sorted(creps(typ,r,lam[0]),key=lambda x:dot(x,x),reverse=True)
    for t in ts:
        if t==lam:v[t]=1;continue
        if dot(t,t)>=ll or (typ=='D' and (sum(lam)-sum(t))%4):continue
        z=0
        for a in roots:
            nex=t
            while True:
                nex=tuple(x+y for x,y in zip(nex,a))
                if dot(nex,nex)>ll:break
                z+=2*dot(nex,a)*v.get(dom(nex,typ),0)
        d=mx-dot(tuple(x+y for x,y in zip(t,rr)),tuple(x+y for x,y in zip(t,rr)))
        if z:
            assert d>0 and z%d==0,(typ,lam,t,z,d)
            v[t]=z//d
    return v
@cache
def bchar(lam):
    return {u:n for q,n in chardom('B',lam).items() for u in orb(q,'B')}
perm4=[(p,(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])) for p in permutations(range(4))]
bweyl=[(tuple((7,5,3,1)[i]*t for i,t in zip(p,s)),par*prod(s)) for p,par in perm4 for s in product((-1,1),repeat=4)]
def mult(wc,q):
    v=[x+y for x,y in zip(q,(7,5,3,1))]
    return sum(s*wc.get(tuple(x-y for x,y in zip(v,r)),0) for r,s in bweyl)
@cache
def branch(lam):
    z=Counter();count=0
    for q,n in chardom('D',lam).items():
        for a in orb(q,'D'):
            w=tuple(sum(x*y for x,y in zip(a,p)) for p in zip(*pos));assert all(t%2==0 for t in w)
            z[tuple(t//2 for t in w)]+=n;count+=n
    assert count==dim(lam)
    pieces={q:mult(z,q) for q in z if q==dom(q)}
    assert min(pieces.values(),default=0)>=0
    return {q:c for q,c in pieces.items() if c}
def mul(A,B):
    z=Counter()
    for u,m in A.items():
        for v,n in B.items():z[tuple(x+y for x,y in zip(u,v))]+=m*n
    return z
@cache
def symvec(w):
    return {u:sum(bchar((2*n,0,0,0)).get(u,0) for n in range(w,-1,-2)) for u in bchar((2*w,0,0,0))} if w>=0 else {}
@cache
def exgrav(n):
    g=bchar((4,0,0,0));rows=[Counter({b0:1})]+[Counter() for _ in range(n)]
    for w,c in g.items():
        for _ in range(c):
            for r in range(n,0,-1):
                rows[r].update({tuple(x+y for x,y in zip(w,q)):v for q,v in rows[r-1].items()})
    return dict(rows[n])
@cache
def defect(w,n):
    t=n+w;out=Counter()
    screens=[(2,2,2,0),(4,0,0,0)] if not t%2 else [(3,1,1,1)]
    for sc in screens:
        whole=mul(symvec(w),bchar(sc))
        if t<max(sc):out.update(whole);continue
        # Parabolic Weyl numerator for B5/P1. Drop the identity from padded minus physical.
        rr=(9,7,5,3,1);v=tuple(x+y for x,y in zip((t,*sc),rr))
        for i in range(5):
            for sig in (1,-1):
                if i==0 and sig==1:continue
                d=(v[0]-sig*v[i])//2
                if d>w:continue
                tail=v[:i]+v[i+1:];lam=tuple(x-y for x,y in zip(tail,rr[1:]))
                sub=mul(symvec(w-d),bchar(lam))
                sg=-sig*(-1)**i
                for a,b in sub.items():out[a]+=sg*b
    assert min(out.values(),default=0)>=0
    return {q:v for q,v in out.items() if v}
def main(w):
    rr=orbital(w);out=[]
    for r in rr:
        k=r['k'];lc=branch(tuple(r['D8']))
        factor=symvec(w) if r['K'] else defect(w,r['n'])
        C=mul(exgrav(4-k),factor);m=r['c']*sum(v*mult(C,q) for q,v in lc.items())
        assert m>=0
        if m:out.append(dict(r,multiplicity=m))
    print('one marked grade',w,[(h,sum(z['multiplicity'] for z in out if z['h']==h)) for h in (1,2,3)],'middle',[(r['k'],r['K'],r['n'],r['multiplicity']) for r in out if r['h']==2],flush=True)
    p=R/f'B7-five-one-mark-{w}.json';p.write_text(json.dumps(dict(w=w,rows=out,all_orbital=rr,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_one_mark.py',R/'B7_five_soft_zero_grade.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':
    import sys
    main(int(sys.argv[1]))
