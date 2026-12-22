"""Resolve the four-dimensional chiral involution on each compatible Spin(7) spherical multiplicity."""
from simplex_lower_price import *
from A0020_spin_factors import conjugate
from A0013_pole_dimensions import sym
from A0012_physical_spin11 import primitive,primes
from itertools import combinations,product,permutations
import numpy as np

def compute(cases,types,N,p):
    roots=np.array([pow(primitive(N,p),i,p) for i in range(N)],np.int64)
    grid=np.array(list(combinations(range(1,(N+1)//2),3)),np.int64).T;x,y,z=grid
    size=len(x);S=np.array([x+b*y+c*z for b,c in product((-1,1),repeat=2)])
    Z=(-roots[np.vstack((2*S,-2*S))%N])%p
    h=sym(Z,14,p);ho=sym(np.vstack((Z,np.ones(size,np.int64))),14,p)
    factor=np.prod(np.ones((1,size),np.int64),axis=0)
    for a in S:factor=factor*(roots[a%N]-roots[-a%N])%p
    T=sym(roots[np.array([0*x,2*x,-2*x,2*y,-2*y,2*z,-2*z])%N],13,p)
    def tv(k):return T[k] if k>=0 else 0
    def target(a,b):
        if not b:return (tv(a)-tv(a-2))%p
        return ((tv(a)-tv(a-2))*(tv(b)-tv(b-4))-(tv(a+1)-tv(a-3))*(tv(b-1)-tv(b-3)))%p
    den=np.ones(size,np.int64)
    for i in range(3):
        for a in [2*grid[i]]+[2*(grid[i]+s*grid[j]) for j in range(i) for s in (-1,1)]:
            den=den*(1-roots[a%N])%p*(1-roots[-a%N])%p
    A=[]
    for mu in cases:
        r=len(mu);a=conjugate(mu)+(0,)*8
        part=tuple(v for v in (a[i]-(r+1)//2 for i in range(4)) if v);k=len(part);H=h if r%2 else ho
        def val(j):return H[j] if j>=0 else 0
        acc=np.zeros(size,np.int64)
        for pr in permutations(range(k)):
            z0=np.ones(size,np.int64)
            for i,c in enumerate(pr):
                u=part[i]-i+c;v=part[i]-i-c-(0 if r%2 else 2)
                z0=z0*(val(u)+(1 if r%2 else -1)*val(v))%p
            acc+=(-1)**sum(u>v for j,v in enumerate(pr) for u in pr[:j])*z0
        if r%2:acc=(acc%p)*factor%p*(pow(2,-1,p) if k else 1)%p
        A.append((acc%p)*den%p)
    B=np.stack([target(a,b) for a,b in types])
    assert size*(p-1)**2<2**62
    return np.stack(A)@B.T%p*pow(N**3,-1,p)%p
def run(save):
    h=load(TRACK/'A0022-high-weight.json');cases=sorted(tuple(mu) for mu,v in h['spinor_shapes'] if mu==[8-x for x in reversed(mu)])
    types=h['spherical_types'];mult={tuple(mu):v for mu,v in h['spinor_shapes']}
    tab={(tuple(mu),tuple(nu)):(a,b,t,I) for mu,nu,a,b,t,I in load(TRACK/'A0020-parity.json')['trace_bounds']}
    # Any twined trace is bounded by its untwined multiplicity. The grid-degree certificate of A22 applies:
    # its weight coordinates are supported on the ordinary weights since the involution commutes with Spin(7).
    p=next(primes(53));control=next(primes(59));a=compute(cases,types,53,p)
    assert p>2*max(max(mult[mu]) for mu in cases) and 53>h['grid_degree']
    a=(a+p//2)%p-p//2
    assert np.array_equal(a%control,compute(cases,types,59,control))
    rows=[]
    for mu,vals in zip(cases,a):
        t=list(map(int,vals));m=mult[mu]
        assert all(abs(u)<=v and not (u+v)%2 for u,v in zip(t,m)),(mu,t,m)
        co,re,old,I=tab[mu,()];assert I==sum(m)
        # The two-component average may have an undetermined relative lift in the A20 bound.
        assert abs(sum(t)) in {abs(co+re)//2,abs(co-re)//2},(mu,sum(t),co,re)
        rows.append([mu,t,m,sum(t),co,re])
    for nm in ('A0022_high_weight.py','A0020_parity.py'):pins[nm]=sha256((TRACK/nm).read_bytes()).hexdigest()
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,types=types,grids=[[53,p],[59,control]],grid_degree=h['grid_degree'],rows=rows)
    if save:(ROOT/'spin7-fibre-twining.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('cases',len(rows),'components',len(rows)*len(types),'total dimension and trace',[(m,sum(c),z) for m,t,c,z,v,w in rows if len(m)==5][:6])
if __name__=='__main__':run('--save' in sys.argv)
