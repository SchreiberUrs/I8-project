"""Mixed seven-Hessian, two-CS Taylor term in the eligible (a,b)=(7,4) block.
Use the explicit routing shifts on six numerator slots, pair every remaining
slot, and sum all placements. This is one specified summand in the UV tensor.
"""
from A0006_mixed_form import *
from A0006_seven_markings import PTS
from itertools import combinations

def waves():
    p,dp=frame()
    e=[nullbasis(i) for i in range(4)]
    f=[nullbasis(i,True) for i in range(4)]
    slopes=(-1,7,1,2,3,4,5)
    H=(0,0,1,-1,4,-9,5);K=(0,0,2,3,-2,-13,10)
    def transverse(j,a,b):
        return tuple(a*(c+slopes[j]*d)+b*(g-slopes[j]*h) for c,d,h,g in zip(e[2],e[3],f[2],f[3]))
    v=[transverse(i,h,k) for i,(h,k) in enumerate(zip(H,K))]
    u=[tuple(-y*h+x*k+w for h,k,w in zip(f[0],f[1],transverse(i,2*i-3,i*i-4)))
       for i,(x,y) in enumerate(PTS)]
    assert all(sum(w[j] for w in v)==0 for j in range(11))
    assert all(dot(q,q)==dot(a,q)==dot(b,q)==dot(n,q)==dot(n,n)==0 for a,b,n,q in zip(p,dp,v,u))
    bar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    for i in range(5,10):bar=bar@G[i]
    def R(k):
        chi=sl(k)@sl(u[-1])@(np.arange(32)*7%13-6)
        assert not np.any(sl(u[-1])@chi)
        return tuple(int(bar@j@chi) for j in G)
    return p,dp,v,u,[R(p[-1]),R(v[-1])]

def numerator(paths):
    ctx=fmpz_mpoly_ctx.get(('A','B','C'));A,B,C=ctx.gens();one=ctx.constant(1)
    cov=[[B+C,-C,-B],[-C,A+C,-A],[-B,-A,A+B]]
    p,dp,v,u,R=waves()
    byleg={leg:g for g,path in enumerate(paths) for leg in path}
    route=[byleg[i//2] for i in range(14)]
    slots=[w for w in u[:6] for _ in range(2)]+[u[-1],None]
    before={}
    for path in paths:
        for j,i in enumerate(path):
            before[i]=[tuple(sum(data[k][a] for k in path[:j]) for a in range(11)) for data in (p,v)]
    def inner(i,j,r):
        return dot(slots[i],R[r] if j==13 else slots[j])
    def shift(i,r):
        s=slots[i] if i!=13 else R[r]
        return [dot(q,s) for q in before[i//2]]
    @cache
    def haf(mask,r):
        if not mask:return one
        bit=mask&-mask;i=bit.bit_length()-1
        return sum((inner(i,j,r)*cov[route[i]][route[j]]*haf(mask^bit^(1<<j),r)
                    for j in range(i+1,14) if mask>>j&1),one*0)
    eligible=[i for i in range(14) if any(before[i//2][0])]
    assert len(eligible)==8
    out=one*0;used=0
    for I in combinations(eligible,6):
        mask=(1<<14)-1-sum(1<<i for i in I);piece=one*0
        for r in (0,1):
            z=[1]
            for i in I:
                b,t=shift(i,r);z=[b*a+t*c for a,c in zip(z+[0],[0]+z)]
            piece+=z[4-r]*haf(mask,r)
        out+=piece;used+=bool(piece)
    assert out
    return {tuple(map(int,e)):int(k) for e,k in out.terms()},used

def residue(T,W,n=7):
    val=Q(0);widths=(4,3,3);dim=35
    for ea,eb,z in T:
        a,b,c=ea+4,eb+3,3*n-ea-eb+3
        for (s,t,v),coef in W.items():
            assert a+b+c+s+t+v==dim
            val+=int(z)*coef*rising(a,s)*rising(b,t)*rising(c,v)*radial(dim,a+s,b+t,c+v)
    return -Q(840,16*fac(n))*val

def main():
    start=time.perf_counter_ns();cpu=time.process_time_ns();controls()
    data=json.loads(Path(__file__).with_name('A0006-native-moments.json').read_bytes())
    assert data['power']==7
    W,used=numerator(paths);out=residue(data['moments'],W);assert out
    print(json.dumps(dict(bidegree=[7,4],exterior_degree=13,power=7,orders=list(paths),
        external_shift_slots=6,eligible_placements=28,nonzero_placements=used,
        path_sum_screen_terms=len(W),screen=[[list(e),str(n)] for e,n in sorted(W.items())],
        period=str(out),shared_geometry_ns=data['wall_ns'],wall_ns=time.perf_counter_ns()-start,
        cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()

