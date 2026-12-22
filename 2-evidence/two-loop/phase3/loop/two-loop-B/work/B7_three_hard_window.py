"""Three-hard collinear complex with independently shifted windows on four minimal soft slots."""
from B7_five_windows import *
def table(r,T,keep=False):
    z=Counter();fac=factorial(4);rows=Counter();bound=0
    for cy in cycles(4):
        perm=fac//zsize(cy)
        for ch in product(*(opts(0,r) for j in cy)):
            A=sum(n*j for (n,K),j in zip(ch,cy));q=sum(j for (n,K),j in zip(ch,cy) if K==0)
            kc=tuple(sorted((j,n%2) for (n,K),j in zip(ch,cy) if K==1));nc=sum(j for j,a in kc)
            nt=tuple(sorted((0,j,n,K) for (n,K),j in zip(ch,cy)))
            sg=(-1)**sum((j-1)*(n+(K==0)) for (n,K),j in zip(ch,cy))
            for h,i in product((1,2,3),range(15)):
                d=h+18-q-i-A
                if d<0:continue
                for mu,c in d7(kc).items():
                    v=bbd(mu,A+d-18,nc)
                    if not v or v[0]!=i:continue
                    l=v[1];odd=(sum(l)//2+sum(j*n for (n,K),j in zip(ch,cy) if K!=1))%2
                    C=T.b4((3,1,1,1)) if odd else T.b4((2,2,2,0))+T.b4((4,0,0,0))
                    a=T.d8(l)*T.weight%T.p*T.const(nt)%T.p*T.harmonic_sum(d,1)%T.p
                    w=int((a*C%T.p).sum()%T.p)
                    tag=tuple(sorted((n,K) for (n,K),j in zip(ch,cy) for _ in range(j)))
                    rows[h,i,d,l,tag]+=c*sg*perm*w
                    bound=max(bound,sum(map(abs,l))//2+2*d+4+4*(4-nc)+14)
    assert 2*T.L>bound
    return {k:(y*pow(fac,-1,T.p)%T.p) for k,y in rows.items() if y%T.p}
def main():
    rr={}
    for r in (2,3,4):
        a=table(r,Window(43,1000003)) if False else table(r,Window(43,10000279)) if False else None
        ps=[];p=43*(10000000//43)+1
        while len(ps)<2:
            if isprime(p):ps.append(p)
            p+=43
        a,b=[table(r,Window(43,p)) for p in ps];assert a==b
        rr[r]=[(k,v) for k,v in a.items()]
        print(r,[sum(v for k,v in a.items() if k[0]==h) for h in (1,2,3)],flush=True)
        if r==3:print('chosen',rr[r],flush=True)
    p=R/'B7-three-collinear-windows.json';p.write_text(json.dumps(dict(rows=rr,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_windows.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
