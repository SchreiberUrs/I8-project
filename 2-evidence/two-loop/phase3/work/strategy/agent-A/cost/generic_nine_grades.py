"""Direct evaluation at nine distinct conserving rays, for modest Cauchy dimensions.

The signed weights are chosen after the nine distinct slopes. The five
residual flag rows and the two momentum rows all have an ordinary lift.
"""
from functools import cache
from itertools import combinations
from random import Random
from time import perf_counter
import numpy as np
from flint import nmod_mat
from cyclic_nine_grades import dimension,seed_table,draw,check_stop

def fixture(p,seed):
    rnd=Random(seed);ts=sorted(rnd.sample(range(-31,42),9));t=np.array(ts,np.int64)
    free=[rnd.randrange(1,16)*rnd.choice((-1,1)) for _ in range(6)]
    inv=nmod_mat([[pow(int(x)%p,k,p) for x in t[-3:]] for k in range(3)],p).inv()
    rhs=nmod_mat([[-sum(v*pow(int(x),k) for v,x in zip(free,t[:6]))%p] for k in range(3)],p)
    w=free+[int(a[0]) for a in (inv*rhs).tolist()]
    if not all(a%p for a in w):return fixture(p,seed+1)
    L=np.array([[1]*9,ts],np.int64)%p;LW=L*np.array(w)%p
    F=nmod_mat(LW[:,:2].tolist(),p).inv()
    Q=(-F*nmod_mat(LW[:,2:].tolist(),p)).tolist()
    comp=np.hstack([np.asarray(Q,dtype=np.int64).T,np.eye(7,dtype=np.int64)])
    # Gauge choice: remove two independent momentum rows from this complement.
    B=np.vstack([L,comp]);rr,d=nmod_mat(B.tolist(),p).transpose().rref()
    piv=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(d)]
    assert d==7 and piv[:2]==[0,1]
    R=B[piv[2:]];assert not np.any(LW@R.T%p) and not np.any(LW@L.T%p)
    return L,R,ts,w
def test(sh,hs,p,seed,mix,extra):
    st=perf_counter();d=dimension(sh)
    if d>3000:raise MemoryError('dense distinct-ray probe is limited to dimension 3000')
    L,R,t,w=fixture(p,seed);rng=np.random.default_rng(98811+seed+d);rnd=Random(1803+seed+d)
    n=d+extra;nb=d+extra*2
    rows=rng.integers(0,p,(n,5,5),dtype=np.int64)@R%p
    T=np.zeros((512,n),np.int64)
    for a,b in combinations(range(9),2):T[(1<<a)|(1<<b)]=(t[b]-t[a])%p
    for h in range(1,6):
        for ix in combinations(range(9),h+2):
            m=sum(1<<i for i in ix)
            for j,k in enumerate(reversed(ix)):T[m]+=(-1)**j*(rows[:,h-1,k]*T[m^(1<<k)]%p)
            T[m]%=p
    for h in range(6):
        j=int(rng.integers(n));ix=tuple(sorted(map(int,rng.choice(9,h+2,False))))
        assert T[sum(1<<i for i in ix),j]==int(nmod_mat(np.vstack([L,rows[j,:h]])[:,ix].tolist(),p).det())
    deg=[2+sum(u>j for u in sh) for j in range(8)]
    proto=[s for h in hs if (s:=seed_table(deg,h)) is not None]
    if not proto:return dict(dimension=d,rank=0,reason='no compatible margins')
    out=[]
    for i in range(nb):
        if i%12==0:check_stop()
        vec=np.zeros(n,np.int64)
        for y in rnd.choices(proto,k=mix):
            m=draw(y,rnd);q=int(rng.integers(1,p))
            for b in m:q=q*T[b]%p
            vec+=q
        out.append((vec%p).tolist())
    rk=nmod_mat(out,p).rank();assert rk<=d
    return dict(dimension=d,rank=rk,slopes=t,weights_mod_p=w,seed=seed,prime=p,mix=mix,extra=extra,
                allowed_prototypes=len(proto),elapsed_s=perf_counter()-st)
