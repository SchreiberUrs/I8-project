"""All tensor weights of the formal Spin(9) oscillator, including height four for positive transverse symbols."""
from rank_three_spin_nine import *
from fractions import Fraction as F
def dimension(lam):
    rho=(7,5,3,1);v=[a+2*b for a,b in zip(rho,lam)]
    return int(prod(F(v[i],rho[i])*prod(F(v[i]**2-v[j]**2,rho[i]**2-rho[j]**2) for j in range(i)) for i in range(4)))
def shapes(s):return [(a,b,c,d) for a in range(2*s+1) for b in range(a+1) for c in range(b+1) for d in range(c+1)]
def calculate(s,mu,br,sh,N,p):
    rt=np.array([pow(primitive(N,p),i,p) for i in range(N)],np.int64)
    slab=np.array(list(combinations(range(1,(N+1)//2),3)),np.int64).T;x,y,z=slab;size=len(x)
    root=rt[np.stack([i*x+j*y+k*z for i,j,k in product((-1,1),repeat=3)])%N]
    fc=char(np.vstack((weights(root,8,p),np.full((1,size),p,np.int64))))
    vec=rt[np.stack((0*x,2*x,-2*x,2*y,-2*y,2*z,-2*z))%N];ext=weights(vec,7,p);H=sym(vec,2*s+2,p)
    def h(a):return H[a] if a>=0 else 0
    @cache
    def determinant(rows,cols):
        if not rows:return np.ones(size,np.int64)
        ans=np.zeros(size,np.int64);a=rows[0]
        for j,c in enumerate(cols):ans+=(-1)**j*((h(a+c)-h(a-c-2))*determinant(rows[1:],cols[:j]+cols[j+1:])%p)
        return ans%p
    def targ(sh):
        t=tuple(y-i for i,y in enumerate(sh) if y);return determinant(t,tuple(range(len(t))))
    den=np.ones(size,np.int64)
    for i in range(3):
        for r in [2*slab[i]]+[2*(slab[i]+sg*slab[j]) for j in range(i) for sg in (-1,1)]:den=den*(1-rt[r%N])%p*(1-rt[-r%N])%p
    den=den*pow(N**3,-1,p)%p;levels=[]
    for j in range(2*s+1):
        g=[i for i,m in enumerate(mu) if sum(m)==4*s-2*j];levels.append(br[g].T@np.stack([fc(mu[i]) for i in g])%p)
    out=[]
    for a in range(2*s+1):
        V=sum((-1)**j*levels[a+j]*ext[j]%p for j in range(min(7,2*s-a)+1))%p*den%p
        T=np.stack([targ((b,c,d)) for aa,b,c,d in sh if aa==a]);assert size*(p-1)**2<2**62
        out.extend((V@T.T%p).T.tolist())
    return np.array(out,np.int64)
def run(save):
    src=ROOT/'rank-three-spin-nine.json';prev=json.loads(src.read_bytes())['rows'];out=[]
    for ar in prev:
        n=ar['n'];s=n-4;bb=[tuple(g) for g in ar['beta']];mu=sorted(g for g in partitions_box(s,8) if sum(g)<=4*s and not sum(g)%2)
        br=branching(s,mu,bb);shape=shapes(s);R=np.zeros((len(shape),len(bb)),object);q=1;ps=[]
        for p in primes(53):
            v=calculate(s,mu,br,shape,53,p);R+=q*((v.astype(object)-R)*pow(q,-1,p)%p);q*=p;ps.append(p)
            if q>2**(8*s):break
        p=next(primes(59));assert np.array_equal(R%p,calculate(s,mu,br,shape,59,p));assert min(R.flat)>=0
        full=np.array([dims(conjugate(g),8)*(1+(sum(g)!=4*s)) for g in mu],object)@br.astype(object)
        assert np.array_equal(np.array([dimension(g) for g in shape],object)@R,full),(n,'full oscillator')
        old={tuple(z)+(0,):m for z,m,*_ in ar['rows']};rows=[]
        for g,v in zip(shape,R):
            if not v.any():continue
            if not g[-1]:assert list(v)==old.pop(g)
            rows.append([g,list(map(int,v))])
        assert not old
        print(n,len(rows),sum(x[-1]>0 for x,m in rows),flush=True)
        out.append(dict(n=n,beta=bb,primes=ps,check=p,rows=rows,whole_fibre=list(map(int,full))))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'rank_three_spin_nine.py',ROOT/'three_plane_jet_fibres.py')},rows=out)
    if save:(ROOT/'complete-spin-nine.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
