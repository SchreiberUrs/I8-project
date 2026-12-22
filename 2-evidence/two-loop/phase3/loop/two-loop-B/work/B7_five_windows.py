"""Variable spinor-bundle cut in each finite five-soft one-particle complex."""
from B7_five_partition_page import *
def opts(w,cut):
    n0=max(0,2-w);assert n0<=cut
    out=[(cut,1)]
    out.extend((n,2) for n in range(n0,cut) if shape_dim(w,n))
    out.extend((n,0) for n in range(cut,w+4) if 128*comb(8+w,8)>shape_dim(w,n))
    return out
def ledger(ws,ct):
    by=Counter(ws);fac=prod(factorial(n) for n in by.values());ds=Counter();bound=Counter();maxexp=0
    for a in product(*(cycles(n) for n in by.values())):
        reps=tuple((w,j) for w,c in zip(by,a) for j in c);perm=fac//prod(zsize(t) for t in a)
        for rr in product(*(opts(w,ct[w]) for w,j in reps)):
            ks=[];const=[];A=q=numK=0;sg=1
            for (w,j),(n,kind) in zip(reps,rr):
                A+=j*n;q+=j*(kind==0);sg*=(-1)**((j-1)*(n+w+(kind==0)))
                if kind==1:ks.append((j,(n+w)%2));numK+=j
                const.append((w,j,n,kind))
            const=tuple(sorted(const));ks=tuple(sorted(ks))
            for mu,v in d7(ks).items():
                both=bbd(mu,A-18,numK)
                if not both:continue
                i,l=both;h=A+q+i-18
                if not 1<=h<=3:continue
                assert sum(l)%2==0
                if (sum(l)//2+sum(j*(w+n) for w,j,n,K in const if K!=1))%2:continue
                maxexp=max(maxexp,sum(abs(x) for x in l)//2+sum(j*(2*w+4*(K!=1)) for w,j,n,K in const)+14)
                ds[h,i,l,const]+=perm*sg*v
                if all(j==1 for w,j in reps):
                    bound[h]+=v*dim(l)*prod(comb(w+8,8) if K==1 else shape_dim(w,n) if K==2 else (128*comb(w+8,8)-shape_dim(w,n)) for w,j,n,K in const)
    return fac,{k:v for k,v in ds.items() if v},bound,maxexp
class Window(Torus):
    @cache
    def const(self,nt):
        if not nt:return 1
        w,j,n,K=nt[-1];p=self.p
        if K==1:x=self.harmonic_sum(w,j)
        elif K==0:x=self.defect(w,n,j)
        else:
            bos=sum(self.b4(sc,j) for sc in ([(3,1,1,1)] if (w+n)%2 else [(4,0,0,0),(2,2,2,0)]))
            x=(self.harmonic_sum(w,j)*bos-self.defect(w,n,j))%p
        return self.const(nt[:-1])*x%p
    @cache
    def rot(self,l,nt):
        return int(((self.d8(l)*self.weight%self.p)*self.const(nt)%self.p).sum()%self.p)
    def row(self,fac,terms):
        out=Counter()
        for (h,i,l,nt),v in terms.items():out[h,i]+=v*self.rot(l,nt)
        return {(h,i):z*pow(fac,-1,self.p)%self.p for (h,i),z in out.items()}
def run(ws,cuts):
    ts={};out=[]
    for ct in cuts:
        fac,ds,bounds,exp=ledger(ws,ct);L=31
        while 2*L<=exp or not isprime(L):L+=2
        mod=1;ans={};ps=[];p=L*(10000000//L)+1
        while mod<=max(bounds.values(),default=0):
            while not isprime(p):p+=L
            if (L,p) not in ts:ts[L,p]=Window(L,p)
            val=ts[L,p].row(fac,ds)
            for k,z in val.items():
                last=ans.get(k,0);ans[k]=last+mod*((z-last)*pow(mod,-1,p)%p)
            mod*=p;ps.append(p);p+=L
        rows=[[h,i,v] for (h,i),v in sorted(ans.items()) if v];assert all(v<=bounds[h] for h,i,v in rows)
        dims=[sum(x[2] for x in rows if x[0]==h) for h in (1,2,3)]
        low=max(0,dims[1]-dims[0]-dims[2])
        out.append(dict(cut=ct,dimensions=dims,lower=low,rows=rows,period=L,primes=ps,bounds=bounds))
        print('window',ws,ct,dims,'lower',low,flush=True)
    p=R/('B7-five-windows-'+''.join(map(str,ws))+'.json')
    p.write_text(json.dumps(dict(w=ws,data=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_partition_page.py',R/'B7_ghost_torus.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    ws=tuple(map(int,sys.argv[1]));group=sorted(set(ws));which=sys.argv[2] if len(sys.argv)>2 else 'small'
    if which=='small':
        rs=[range(max(0,2-w),w+5,1 if w==0 else 2) for w in group]
    else:rs=[list(map(int,v.split(','))) for v in which.split('/')]
    run(ws,[dict(zip(group,r)) for r in product(*rs)])
