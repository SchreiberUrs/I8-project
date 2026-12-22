"""Cone bound for detecting collinear scalar classes by powers of a transverse component."""
from B7_five_relative_windows import *
from functools import cache
@cache
def spec(b,n,K):
    H=irrdim((2*b,0,0,0));w=4
    def value(w,n):
        if K==1:return comb(8+w,8)
        if n<0:return 0 if K==2 else 128*comb(8+w,8)
        v=shape_dim(w,n)
        return v if K==2 else 128*comb(8+w,8)-v
    return H*value(w+b,n+b)-value(w,n)
class ConeT(Window):
    @cache
    def mark(self,b,n,K):
        def term(w,n):
            if n<0:
                if K==2:return 0
                if K==0:
                    bos=(self.b4((3,1,1,1)) if (w+n)%2 else self.b4((2,2,2,0))+self.b4((4,0,0,0)))
                    return self.harmonic_sum(w,1)*bos%self.p
            return self.const(((w,1,n,K),))
        return (self.b4((2*b,0,0,0))*term(4+b,n+b)-term(4,n))%self.p
    @cache
    def part(self,b,n,K,l,nt):
        return int((self.d8(l)*self.weight%self.p*self.const(nt)%self.p*self.mark(b,n,K)%self.p).sum()%self.p)
def go(b,cut):
    # For a cut below zero a second tail with only the source switched
    # at zero would be required, so we take all cuts nonnegative.
    assert cut>=0
    mo=[(n,2) for n in range(-b,cut) if spec(b,n,2)]+[(cut,1)]+[(n,0) for n in range(cut,8) if spec(b,n,0)]
    data=Counter();bound=Counter();exp=0
    for cyc in cycles(4):
        for cs in product(*(opts(0,3) for j in cyc)):
            nt=tuple(sorted((0,j,n,K) for j,(n,K) in zip(cyc,cs)));sg=(-1)**sum((j-1)*(n+(K==0)) for _,j,n,K in nt)
            t=sum(j*n for _,j,n,K in nt);q0=sum(j for _,j,n,K in nt if K==0)
            for n,K in mo:
                A=t+n;q=q0+(K==0)
                ks=tuple(sorted([(j,n0%2) for _,j,n0,V in nt if V==1]+([(1,(4+n)%2)] if K==1 else [])));k=sum(j for j,_ in ks)
                for mu,c in d7(ks).items():
                    v=bbd(mu,A-18,k)
                    if not v:continue
                    i,l=v;h=A+q+i-18
                    if h not in (1,2):continue
                    if (sum(l)//2+sum(j*n0 for _,j,n0,V in nt if V!=1)+(n if K!=1 else 0))%2:continue
                    data[h,i,n,K,l,nt]+=c*sg*(24//zsize(cyc))
                    exp=max(exp,14+sum(abs(a) for a in l)//2+sum(j*4*(V!=1) for _,j,n0,V in nt)+2*(4+2*b)+4*(K!=1))
                    if all(j==1 for j in cyc):
                        bound[h]+=c*dim(l)*spec(b,n,K)*prod(1 if V==1 else shape_dim(0,n0) if V==2 else 128-shape_dim(0,n0) for _,j,n0,V in nt)
    L=31
    while 2*L<=exp or not isprime(L):L+=2
    mod=1;v={};p=L*(10000000//L)+1;ps=[]
    while mod<=max(bound.values(),default=0):
        while not isprime(p):p+=L
        T=tor(L,p);a=Counter()
        for (h,i,n,K,l,nt),c in data.items():
            if c:a[h,i,n,K]+=c*T.part(b,n,K,l,nt)
        for k,x in a.items():
            last=v.get(k,0);v[k]=last+mod*((x*pow(24,-1,p)-last)*pow(mod,-1,p)%p)
        ps.append(p);mod*=p;p+=L
    rows=[(key,a) for key,a in sorted(v.items()) if a];assert all(x<=bound[key[0]] for key,x in rows)
    return dict(rows=rows,dims=[sum(x for key,x in rows if key[0]==h) for h in (1,2)],cut=cut,primes=ps,period=L)
@cache
def tor(L,p):return ConeT(L,p)
if __name__=='__main__':
    import sys
    for b in map(int,sys.argv[1:]):
        a=[]
        for cut in range(5):
            z=go(b,cut);a.append(z);print(b,cut,z['dims'],flush=True)
        p=R/f'B7-transverse-cone-{b}.json';p.write_text(json.dumps(dict(b=b,data=a,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (R/'B7_five_relative_windows.py',Path(__file__))}),separators=(',',':'))+'\n');print(sha256(p.read_bytes()).hexdigest(),flush=True)
