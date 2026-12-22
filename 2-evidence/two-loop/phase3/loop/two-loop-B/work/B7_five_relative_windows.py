"""Exact pages, with different longitudinal harmonic quotients on different label orbits."""
from B7_five_windows import *
from collections import namedtuple
Leg=namedtuple('Leg','tag w rel')
@cache
def actual(g,n):
    return shape_dim(g.w,n)-(shape_dim(g.w-2,n) if g.rel and g.w>=2 else 0)
def multpol(g):
    return comb(8+g.w,8)-(comb(6+g.w,8) if g.rel and g.w>=2 else 0)
def options(g,r):
    n0=next(n for n in range(g.w+6) if actual(g,n));assert r>=n0,(g,r,n0)
    return [(n,2) for n in range(n0,r) if actual(g,n)]+[(r,1)]+[(n,0) for n in range(r,g.w+4) if actual(g,n)<128*multpol(g)]
class RWindow(Window):
    @cache
    def single(self,g,j,n,K):
        def raw(w):
            if w<0:return 0
            return self.const(((w,j,n,K),))
        return (raw(g.w)-(raw(g.w-2) if g.rel else 0))%self.p
    @cache
    def many(self,data):
        if not data:return 1
        return self.many(data[:-1])*self.single(*data[-1])%self.p
    @cache
    def invariant(self,l,data):
        return int(((self.d8(l)*self.weight%self.p)*self.many(data)%self.p).sum()%self.p)
def pivots(terms,cut):
    ans=Counter();bound=Counter();exp=0
    for modes in product(*(cycles(m) for g,m in terms)):
        slots=tuple((g,j) for (g,m),cyc in zip(terms,modes) for j in cyc)
        fac=prod(factorial(m) for g,m in terms);numbers=fac//prod(zsize(cyc) for cyc in modes)
        for ns in product(*(options(g,cut[g]) for g,j in slots)):
            vals=tuple(sorted((g,j,n,K) for (g,j),(n,K) in zip(slots,ns)))
            A=sum(j*n for g,j,n,K in vals);q=sum(j for g,j,n,K in vals if K==0)
            ks=tuple(sorted((j,(n+g.w)%2) for g,j,n,K in vals if K==1));k=sum(j for j,_ in ks)
            phase=(-1)**sum((j-1)*(n+g.w+(K==0)) for g,j,n,K in vals)
            for mu,v in d7(ks).items():
                orb=bbd(mu,A-18,k)
                if not orb:continue
                i,l=orb;h=A+q+i-18
                if h not in (1,2,3) or (sum(l)//2+sum(j*(g.w+n) for g,j,n,K in vals if K!=1))%2:continue
                key=tuple((g.tag,tuple(sorted(n+(K==0) for gg,j,n,K in vals if gg==g for _ in range(j)))) for g,m in terms)
                exp=max(exp,14+sum(abs(x) for x in l)//2+sum(j*(2*g.w+4*(K!=1)) for g,j,n,K in vals))
                ans[h,i,key,l,vals]+=phase*numbers*v
                if all(j==1 for g,j in slots):
                    bound[h]+=v*dim(l)*prod(multpol(g) if K==1 else actual(g,n) if K==2 else 128*multpol(g)-actual(g,n) for g,j,n,K in vals)
    return ans,bound,exp,fac
def window(terms,cut):
    ans,bound,exp,fac=pivots(terms,cut);L=31
    while 2*L<=exp or not isprime(L):L+=2
    ps=[];tot={};mod=1;p=L*(10000000//L)+1
    while mod<=max(bound.values(),default=0):
        while not isprime(p):p+=L
        T=torus(L,p);a=Counter();inv=pow(fac,-1,p)
        for (h,i,k,l,vals),v in ans.items():
            if v:a[h,i,k]+=v*T.invariant(l,vals)
        for k,t in a.items():
            old=tot.get(k,0);tot[k]=old+mod*((t*inv-old)*pow(mod,-1,p)%p)
        ps.append(p);mod*=p;p+=L
    rows=[(h,i,k,t) for (h,i,k),t in sorted(tot.items()) if t];assert all(0<t<=bound[h] for h,i,k,t in rows)
    return rows,L,ps
@cache
def torus(L,p):return RWindow(L,p)
def concise(rows):
    return [sum(t for h,i,k,t in rows if h==u) for u in (1,2,3)]
if __name__=='__main__':
    import sys
    gs=(Leg(0,0,False),Leg(1,int(sys.argv[1]),True));terms=list(zip(gs,(4,1)))
    result=[]
    for a in (2,3,4):
        for b in range(next(n for n in range(15) if actual(gs[1],n)),gs[1].w+6):
            rows,L,ps=window(terms,dict(zip(gs,(a,b))));ds=concise(rows)
            result.append(dict(cuts=(a,b),dims=ds,rows=rows,period=L,primes=ps))
            print(gs[1].w,a,b,ds,flush=True)
    path=R/f'B7-five-rel-{gs[1].w}.json'
    path.write_text(json.dumps(dict(data=result,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_windows.py',R/'B7_five_mark_hardening.py')}),separators=(',',':'))+'\n')
    print(sha256(path.read_bytes()).hexdigest())
