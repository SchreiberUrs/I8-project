"""Four-plane chiral reversal on each Spin(3) summand of the eight-plane angular coefficient."""
from spin7_fibre_twining import *
from normal_jet_spherical import chamber
from A0020_spin_factors import char
from A0013_pole_dimensions import weights
from time import monotonic

def calc(cases,N,p,flip):
    roots=np.array([pow(primitive(N,p),i,p) for i in range(N)],np.int64)
    if flip:
        yz=np.array([(x,z) for x in range(1,(N+1)//2) for z in range(1,(N+1)//2)],np.int64).T;x,z=yz;b=len(x);ones=np.ones(b,np.int64)
        Y=[((-1 if t==1 else 1)*roots[(s*x+t*z)%N])%p for s,t in product((-1,1),repeat=2)]
        Yi=[((-1 if t==1 else 1)*roots[(-s*x-t*z)%N])%p for s,t in product((-1,1),repeat=2)]
        V=np.stack([ones,-ones,roots[(2*x)%N],roots[(-2*x)%N]])%p
        den=ones.copy()
        for a in (4*x,2*z):den=den*(1-roots[a%N])%p*(1-roots[-a%N])%p
        denom=N**2
    else:
        tuples=[(x+(z,),s) for x,s in chamber(4,N) for z in range(1,(N+1)//2)]
        grid=np.array([v for v,s in tuples],np.int64).T;x,y,z=grid;b=len(x);ones=np.ones(b,np.int64)
        Y=[roots[(x+i*y+j*z)%N] for i,j in product((-1,1),repeat=2)]
        Yi=[roots[(-x-i*y-j*z)%N] for i,j in product((-1,1),repeat=2)]
        V=roots[np.array([2*x,-2*x,2*y,-2*y])%N];den=np.array([s for v,s in tuples],np.int64)
        for a in (2*(x-y),2*(x+y),2*z):den=den*(1-roots[a%N])%p*(1-roots[-a%N])%p
        denom=N**3
    F=np.stack(Y+Yi);e=weights(F,8,p)
    ordinary=char(np.vstack((e,np.full((1,b),p,np.int64))))
    H0=sym(V,12,p);normal=char(np.vstack((H0,np.full((1,b),p,np.int64))))
    Z=(-F*F)%p;hh=sym(Z,14,p);ho=sym(np.vstack((Z,ones)),14,p)
    factor=ones.copy()
    for a,c in zip(Y,Yi):factor=factor*(a-c)%p
    targets=np.stack([sum(roots[(2*h*z)%N] for h in range(-s,s+1))%p for s in (2,4,6,8,10)])
    assert b*(p-1)**2<2**62
    from functools import cache
    @cache
    def folded(mu):
        r=len(mu);la=conjugate(mu)+(0,)*8
        sh=tuple(v for v in (la[i]-(r+1)//2 for i in range(4)) if v);k=len(sh)
        H=hh if r%2 else ho;total=np.zeros(b,np.int64)
        for pr in permutations(range(k)):
            term=ones.copy()
            for i,c in enumerate(pr):
                a=sh[i]-i+c;d=sh[i]-i-c-(0 if r%2 else 2)
                term=term*((H[a] if a>=0 else 0)+(1 if r%2 else -1)*(H[d] if d>=0 else 0))%p
            total+=(-1)**sum(u>v for j,v in enumerate(pr) for u in pr[:j])*term
        if r%2:total=(total%p)*factor%p*(pow(2,-1,p) if k else 1)%p
        return total%p
    A=[];T=[]
    for mu,nu in cases:
        a=normal(nu)*den%p;A.append(a*ordinary(mu)%p);T.append(a*folded(mu)%p)
    scale=pow(denom,-1,p)
    return np.stack([(np.stack(A)@targets.T%p)*scale%p,(np.stack(T)@targets.T%p)*scale%p])
def run(save):
    fact=load(ROOT/'angular-jet-factors.json')['rows'];ref={(tuple(mu),tuple(nu)):v for mu,nu,v in fact}
    cases=sorted(k for k in ref if k[0]==tuple(8-x for x in reversed(k[0])))
    bd=max(max(ref[k]) for k in cases)
    assert max(sum(min(x,8-x) for x in mu) for mu,nu in cases)+max(20,max(2*sum(nu) for mu,nu in cases))+10<53
    def both(N,p):return (calc(cases,N,p,False)+calc(cases,N,p,True))%p*pow(2,-1,p)%p
    R=np.zeros((2,len(cases),5),object);mod=1;ps=[]
    for p in primes(53):
        v=both(53,p);R+=mod*((v.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;ps.append(p)
        if mod>2*bd:break
    for ix,x in np.ndenumerate(R):
        if 2*x>mod:R[ix]-=mod
    pp=next(primes(59));assert np.array_equal(R%pp,both(59,pp))
    rows=[]
    for k,x,t in zip(cases,R[0],R[1]):
        x=list(map(int,x));t=list(map(int,t));assert x==ref[k],(k,x,ref[k])
        assert all(abs(b)<=a and (a+b)%2==0 for a,b in zip(x,t)),(k,x,t)
        rows.append([*k,x,t])
    for nm in ('normal_jet_spherical.py','spin7_fibre_twining.py',Path(__file__).name):pins[nm]=sha256((ROOT/nm).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,averaged_dimension_bound=bd,grids=[[53,ps],[59,pp]],rows=rows)
    if save:(ROOT/'angular-orientation-traces.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
    print('cost-selected nonzero signature shapes',len(cases),'five spin grades each', 'max multiplicity',bd)
if __name__=='__main__':run('--save' in sys.argv)
