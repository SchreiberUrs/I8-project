"""Recover angular-jet multiplicities by source sector and compare all native four-plane grade totals."""
from simplex_reordered_allocation import *
from A0022_angular_grades import ctx
from A0012_physical_spin11 import primes
from math import lcm
import numpy as np
def run(save):
    old=load(TRACK/'A0020-angular-gale-rank.json')['rows'];fix={(n,j,m,tuple(mu),tuple(nu)):L for tag,n,j,m,mu,nu,x,D,r,L,t in price('horizontal')['sectors_with_negative_differentials'] if tag=='angular'}
    keys=sorted({(tuple(mu),tuple(nu)) for n,j,m,mu,nu,x,l,alt,c,t,I in old if fix.get((n,j,m,tuple(mu),tuple(nu)),alt)>0 and I})
    iv={(tuple(mu),tuple(nu)):I for n,j,m,mu,nu,x,l,alt,c,t,I in old};bd=max(iv[k] for k in keys)
    def combine(N,M,p):
        return (ctx['calc'](keys,N,M,p,False)+ctx['calc'](keys,N,M,p,True))%p*pow(2,-1,p)%p
    R=np.zeros((5,len(keys)),object);mod=1;ps=[]
    for p in primes(lcm(29,47)):
        t=combine(29,47,p);R+=mod*((t.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;ps.append(p)
        if mod>bd:break
    pc=next(primes(lcm(31,53)));assert np.array_equal(R%pc,combine(31,53,pc))
    assert all(0<=v<=bd for v in R.flat)
    factors={k:list(map(int,R[:,i])) for i,k in enumerate(keys)}
    assert all(sum(v)==iv[k] for k,v in factors.items())
    bucket=defaultdict(int)
    for n,j,m,mu,nu,x,l,alt,c,t,I in old:
        mu=tuple(mu);nu=tuple(nu);L=fix.get((n,j,m,mu,nu),alt)
        if L and I:
            for i,v in enumerate(factors[mu,nu]):bucket[n,len(nu),2*i+2]+=L*v
    ref=price('angular-grades')['rows'];assert {k:v for k,v in bucket.items() if v}=={(n,l,s):v for n,l,s,v in ref}
    for nm in ('A0022_angular_grades.py','A0020_angular_factors.py'):pins[nm]=sha256((TRACK/nm).read_bytes()).hexdigest()
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,dimension_bound=bd,grids=[[29,47,ps],[31,53,pc]],rows=[[mu,nu,v] for (mu,nu),v in factors.items()])
    if save:(ROOT/'angular-jet-factors.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
    print('factors',len(keys),'independent aggregate crosschecks',len(ref),flush=True)
if __name__=='__main__':run('--save' in sys.argv)
