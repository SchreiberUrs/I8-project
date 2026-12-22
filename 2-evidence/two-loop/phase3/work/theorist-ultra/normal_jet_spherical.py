"""Absolute transverse-jet restrictions on q-dimensional normal velocities, q=1,2,3."""
from simplex_lower_price import *
from A0020_spin_factors import char,dims,conjugate
from A0013_pole_dimensions import weights,sym
from A0012_physical_spin11 import primitive,primes
from itertools import combinations,product
from collections import defaultdict
from time import monotonic
import numpy as np

def chamber(d,N):
    rank=d//2
    if not rank:return [((),1)]
    # The integrands are invariant under all sign changes, including the outer reflection in even dimension.
    return [(v,1 if d%2 or 0 in v else 2) for v in combinations(range(1 if d%2 else 0,(N+1)//2),rank)]
def compute(case,types,q,N,p):
    d=7-q
    tup=[(a+b,s*t) for a,s in chamber(q,N) for b,t in chamber(d,N)]
    grid=np.array([v for v,z in tup],np.int64).T;den=np.array([z for v,z in tup],np.int64)
    roots=np.array([pow(primitive(N,p),i,p) for i in range(N)],np.int64)
    sub=[grid[:q//2],grid[q//2:]];unit=np.zeros(len(tup),np.int64)
    def vker(a,dim):
        arr=[unit] if dim%2 else []
        for x in a:arr.extend([2*x,-2*x])
        return roots[np.stack(arr)%N]
    for a,dim in zip(sub,(q,d)):
        for i in range(len(a)):
            rr=([2*a[i]] if dim%2 else [])+[2*(a[i]+s*a[j]) for j in range(i) for s in (-1,1)]
            for v in rr:den=den*(1-roots[v%N])%p*(1-roots[-v%N])%p
    H=sym(vker(sub[1],d),13,p);defn=lambda k:H[k] if k>=0 else 0
    def target(a,b):
        h=defn
        if not b:return (h(a)-h(a-2))%p
        return ((h(a)-h(a-2))*(h(b)-h(b-4))-(h(a+1)-h(a-3))*(h(b-1)-h(b-3)))%p
    B=np.stack([target(a,b) for a,b in types]);v=sym(vker(sub[0],q),8,p)
    vc=char(np.vstack((v,np.full((1,len(tup)),p,np.int64))))
    spin=weights(roots[np.stack([s*grid[0]+t*grid[1]+u*grid[2] for s,t,u in product((-1,1),repeat=3)])%N],8,p)
    fc=char(np.vstack((spin,np.full((1,len(tup)),p,np.int64))))
    assert len(tup)*(p-1)**2<2**62
    out=np.zeros((len(case),len(types)),np.int64);by=defaultdict(list)
    for i,(mu,nu) in enumerate(case):by[nu].append(i)
    for nu,ii in by.items():
        A=np.stack([fc(case[i][0]) for i in ii]);w=den*vc(nu)%p
        out[ii]=((A*w%p)@B.T%p)*pow(N**3,-1,p)%p
    return out
def run(save):
    tab=load(TRACK/'A0020-gale-rank.json')['rows'];allcase=sorted({(tuple(mu),tuple(nu)) for n,j,m,mu,nu,old,L,alt,c,t,I in tab if j and alt and I})
    types=[(a,b) for a in range(0,11,2) for b in range(0,a+1,2)]
    spin={tuple(mu):s for mu,s in load(TRACK/'A0021-rankfive.json')['Spin6_singlets']};rows=[];logs=[];st=monotonic()
    for q in (1,2,3):
        case=[k for k in allcase if len(k[1])<=q]
        bd=max(dims(conjugate(mu),8)*dims(nu,q) for mu,nu in case)
        deg=max(sum(min(a,8-a) for a in mu) for mu,nu in case)+max(20,2*max(nu[0] for mu,nu in case))+10
        N=53;assert deg<N
        R=np.zeros((len(case),len(types)),object);mod=1;ps=[]
        for p in primes(N):
            t=compute(case,types,q,N,p);R+=mod*((t.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;ps.append(p)
            if mod>bd:break
        assert all(0<=v<=bd for v in R.flat)
        pp=next(primes(59));assert np.array_equal(R%pp,compute(case,types,q,59,pp))
        for i,(mu,nu) in enumerate(case):
            if q==1:assert R[i,0]==spin[mu],(mu,R[i,0],spin[mu])
            rows.append([q,mu,nu,list(map(int,R[i]))])
        logs.append([q,bd,deg,N,ps,59,pp])
        print('q',q,'cases',len(case),'seconds',round(monotonic()-st,1),flush=True)
    for s in ('A0020_spin_factors.py','A0021_rankfive.py','A0022_high_weight.py'):pins[s]=sha256((TRACK/s).read_bytes()).hexdigest()
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,types=types,runs=logs,rows=rows)
    if save:(ROOT/'normal-jet-spherical.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
