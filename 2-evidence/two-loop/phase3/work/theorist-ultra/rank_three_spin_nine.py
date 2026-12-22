"""Common formal Spin(9) branching for the physical Spin(8) normal-plane and four-plane helicity cuts."""
from three_plane_jet_fibres import *
from itertools import permutations
from collections import Counter
@cache
def symweights(k):
    out=[]
    for d in range(k+1):out.append(Counter())
    out[0][(0,0,0)]=1
    for w in ((0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
        for d in range(1,k+1):
            for x,v in out[d-1].items():out[d][tuple(a+b for a,b in zip(x,w))]+=v
    return out[k]
@cache
def formal(lam,h):
    R=(7,5,3,1);u=tuple(i+2*j for i,j in zip(R,(*lam,0)));target=(h,0,0)
    mult=0
    for perm in permutations(range(4)):
        ps=(-1)**sum(a>b for j,b in enumerate(perm) for a in perm[:j])
        for signs in product((-1,1),repeat=4):
            t=tuple((s*u[i]-v)//2 for i,v,s in zip(perm,R,signs));k=t[0]
            if k<0:continue
            mult+=ps*prod(signs)*symweights(k)[tuple(a-b for a,b in zip(target,t[1:]))]
    a,b,c=lam
    trace=sum((-1)**(a+b+c-i-j) for i in range(b,a+1) for j in range(c,b+1) if i>=h>=j)
    assert mult>=abs(trace) and not (mult-trace)%2,(lam,h,mult,trace)
    return mult,(mult+trace)//2
@cache
def targets(a):return [(b,c) for b in range(a+1) for c in range(b+1)]
def fourier(n,bb,mu,branch,N,p):
    s=n-4;B=2*s;rt=np.array([pow(primitive(N,p),j,p) for j in range(N)],np.int64)
    grid=np.array(list(combinations(range(1,(N+1)//2),3)),np.int64).T;x,y,z=grid;K=len(x)
    E=weights(rt[np.stack([i*x+j*y+l*z for i,j,l in product((-1,1),repeat=3)])%N],8,p)
    fc=char(np.vstack((E,np.full((1,K),p,np.int64))))
    vec=rt[np.stack([x*0,2*x,-2*x,2*y,-2*y,2*z,-2*z])%N];ext=weights(vec,7,p);H=sym(vec,B+2,p)
    h=lambda t:H[t] if t>=0 else 0
    def gamma(b,c):
        if c==0:return (h(b)-h(b-2))%p
        return ((h(b)-h(b-2))*(h(c)-h(c-4))-(h(b+1)-h(b-3))*(h(c-1)-h(c-3)))%p
    den=np.ones(K,np.int64)
    for i in range(3):
        for root in [2*grid[i]]+[2*(grid[i]+sg*grid[j]) for j in range(i) for sg in (-1,1)]:
            den=den*(1-rt[root%N])%p*(1-rt[-root%N])%p
    den=den*pow(N**3,-1,p)%p;levels=[]
    for j in range(B+1):
        g=[i for i,t in enumerate(mu) if sum(t)==4*s-2*j]
        levels.append(branch[g].T@np.stack([fc(mu[i]) for i in g])%p)
    out=[]
    for a in range(B+1):
        v=sum((-1)**j*levels[a+j]*ext[j]%p for j in range(min(7,B-a)+1))%p*den%p
        T=np.stack([gamma(b,c) for b,c in targets(a)])
        assert K*(p-1)**2<2**62
        out.extend((v@T.T%p).T.tolist())
    return np.array(out,np.int64)
def run(save):
    atlas=ROOT/'rank-three-branch-atlas.json';old=json.loads(atlas.read_bytes())['rows'];out=[]
    for ar in old:
        n=ar['n'];s=n-4;bb=[tuple(b) for b in ar['beta']];labels=np.array(ar['label'],np.int64)
        mu=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2);M=branching(s,mu,bb)
        # Upper bound on an individual occurrence is the whole residual Clifford module dimension.
        B=2**(8*s);mod=1;shape=[(a,b,c) for a in range(2*s+1) for b,c in targets(a)];R=np.zeros((len(shape),len(bb)),object);ps=[]
        for p in primes(53):
            v=fourier(n,bb,mu,M,53,p);R+=mod*((v.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;ps.append(p)
            if mod>B:break
        p=next(primes(59));assert np.array_equal(R%p,fourier(n,bb,mu,M,59,p));assert min(R.flat)>=0 and max(R.flat)<=B
        R=R.astype(np.int64);rr=[]
        for j,lam in enumerate(shape):
            if not R[j].any():continue
            a,b,c=lam
            xi=[(u,v) for u in range(b,a+1) for v in range(c,b+1) if not u%2 and not v%2]
            both=[formal(lam,h) for h in range(a+1)]
            assert sum(t for h,(v,t) in enumerate(both) if not h%2)==len(xi) if not sum(lam)%2 else True
            rr.append([lam,R[j].tolist(),xi,both])
        for u,v,co,tr in ar['spherical']:
            rr0=[(lam,np.array(z)) for lam,z,xi,both in rr if (u,v) in xi]
            recon=sum((z for lam,z in rr0),np.zeros(len(bb),np.int64))
            trace=sum(((-1)**sum(lam)*z for lam,z in rr0),np.zeros(len(bb),np.int64))
            assert np.array_equal(recon,co),(n,u,v,'char')
            assert np.array_equal(trace,tr),(n,u,v,'reflection',trace.tolist(),tr)
        oldabs=sum(int(labels@np.array(z))*len(xi) for lam,z,xi,both in rr if sum(lam)%2==0)
        newabs=sum(int(labels@np.array(z))*sum(t for h,(v,t) in enumerate(both) if h in (0,2,4)) for lam,z,xi,both in rr if sum(lam)%2==0)
        print(n,len(rr),oldabs,newabs,flush=True)
        out.append(dict(n=n,beta=bb,labels=labels.tolist(),rows=rr,old=oldabs,axial=newabs,primes=ps,check=p))
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),atlas,ROOT/'three_plane_jet_fibres.py')},rows=out)
    if save:(ROOT/'rank-three-spin-nine.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
