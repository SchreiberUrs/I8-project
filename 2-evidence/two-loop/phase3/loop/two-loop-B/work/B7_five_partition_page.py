"""All Bose permutations on arbitrary five-soft longitudinal deficits, with true finite quotients."""
from B7_ghost_torus import *
from B7_five_mark_hardening import shape_dim
from math import factorial
from collections import defaultdict
@cache
def cycles(n,cap=20):
    if not n:return [()]
    return [(a,*r) for a in range(min(n,cap),0,-1) for r in cycles(n-a,a)]
@cache
def d7(cyc):
    if not cyc:return {(0,)*7:1}
    a,odd=cyc[-1];r=rho(7);v=Counter()
    for wt in product((-1,1),repeat=7):
        if prod(wt)!=(-1)**odd:continue
        for q,c in d7(cyc[:-1]).items():
            t,s=orbit([x+y+a*z for x,y,z in zip(q,r,wt)])
            if s:v[tuple(x-y for x,y in zip(t,r))]+=s*c
    return {q:c for q,c in v.items() if c}
def choices(w):
    start=max(0,2-w)
    defsize=lambda n:128*comb(8+w,8)-shape_dim(w,n)
    return [(start,1)]+[(n,0) for n in range(start,w+4) if defsize(n)]
def zsize(cy):
    return prod(v**a*factorial(a) for v,a in Counter(cy).items())
def diagram(ws):
    by=Counter(ws);fac=prod(factorial(n) for n in by.values());ds=Counter();bound=Counter();maxexp=0
    for a in product(*(cycles(n) for n in by.values())):
        reps=tuple((w,j) for w,c in zip(by,a) for j in c);perm=fac//prod(zsize(t) for t in a)
        for rr in product(*(choices(w) for w,j in reps)):
            ks=[];const=[];A=q=0;sg=1
            for (w,j),(n,K) in zip(reps,rr):
                A+=j*n;q+=j*(1-K);sg*=(-1)**((j-1)*(n+w+1-K))
                if K:ks.append((j,(n+w)%2))
                const.append((w,j,n,K))
            const=tuple(sorted(const));ks=tuple(sorted(ks));numK=5-q
            for mu,v in d7(ks).items():
                both=bbd(mu,A-18,numK)
                if not both:continue
                i,l=both;h=A+q+i-18
                if not 1<=h<=3:continue
                # Every Spin9 weight in one representation has the same central parity.
                assert sum(l)%2==0
                if (sum(l)//2+sum(j*(w+n) for w,j,n,K in const if not K))%2:continue
                maxexp=max(maxexp,sum(abs(x) for x in l)//2+sum(j*(2*w+4*(not K)) for w,j,n,K in const)+14)
                ds[h,i,l,const]+=perm*sg*v
                if all(j==1 for w,j in reps):
                    bound[h]+=v*dim(l)*prod(comb(w+8,8) if K else (128*comb(w+8,8)-shape_dim(w,n)) for w,j,n,K in const)
    return fac,{k:v for k,v in ds.items() if v},bound,maxexp
def evals(T,fac,terms):
    p=T.p;mod=defaultdict(int)
    @cache
    def other(const):
        if not const:return 1
        w,j,n,K=const[-1]
        x=T.harmonic_sum(w,j) if K else T.defect(w,n,j)
        return x*other(const[:-1])%p
    for (h,i,l,const),v in terms.items():
        d=T.d8(l);mod[h,i]+=v*int(((d*T.weight%p)*other(const)%p).sum()%p)
    return {k:(c*pow(fac,-1,p))%p for k,c in mod.items()}
def run(ws):
    fac,ds,bounds,exp=diagram(ws);L=31
    while 2*L<=exp or not isprime(L):L+=2
    mod=1;ans={};ps=[];p=L*(10000000//L)+1
    while mod<=max(bounds.values()):
        while not isprime(p):p+=L
        T=Torus(L,p);T.checks();v=evals(T,fac,ds)
        for k,z in v.items():
            last=ans.get(k,0);ans[k]=last+mod*((z-last)*pow(mod,-1,p)%p)
        mod*=p;ps.append(p);p+=L
        print(ws,'prime',ps[-1],'period',L,'terms',len(ds),flush=True)
    assert all(0<=c<=bounds[h] for (h,i),c in ans.items())
    rows=[[h,i,v] for (h,i),v in sorted(ans.items()) if v];dims=[sum(x[2] for x in rows if x[0]==h) for h in (1,2,3)]
    p=R/('B7-five-partition-'+''.join(map(str,ws))+'.json')
    p.write_text(json.dumps(dict(w=ws,dimensions=dims,lower=max(0,dims[1]-dims[0]-dims[2]),rows=rows,terms=len(ds),period=L,exponent_bound=exp,raw_bound=bounds,primes=ps,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_ghost_torus.py',R/'B7_five_mark_hardening.py')}),separators=(',',':'))+'\n')
    print('certified',ws,dims,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    for w in sys.argv[1:]:run(tuple(map(int,w)))
