"""Single-Gram, scalar-coordinate cost for the compulsory b=3 primitive.
Two transverse flavours share one Cartesian axis; the third is independent.
The two-forest cubics are obtained from the actual graph cuts.
"""
from A0006_ninth import *
from A0006_reachable import waves as external_waves
from A0006_seven_markings import PTS
from itertools import combinations
from functools import lru_cache

def pair(a,b):return sum(x*y for x,y in zip(a,b))
def restore(R):
    # Correct the dual-plane coordinates on the first two legs along their
    # mass-shell tangent, so both total dual coordinates vanish.
    x,y=zip(*PTS)
    sx=-sum(u for u,v in R);sy=-sum(v for u,v in R)
    d=x[0]*y[1]-y[0]*x[1]
    h0=Q(x[1]*sx+y[1]*sy,d);h1=-Q(x[0]*sx+y[0]*sy,d)
    out=list(R)
    for j,h in enumerate((h0,h1)):out[j]=(R[j][0]-y[j]*h,R[j][1]+x[j]*h)
    assert tuple(map(sum,zip(*out)))==(0,0)
    return out
def cuts():
    edge=[];P=paths
    for row in P:
        q=(7,)+row+(8,);edge+=list(zip(q,q[1:]))
    for absent in combinations(range(10),3):
        L=list(range(9))
        def root(i):
            while i!=L[i]:i=L[i]
            return i
        for j,(a,b) in enumerate(edge):
            if j not in absent:L[root(a)]=root(b)
        if len({root(j) for j in range(9)})!=2:continue
        S=tuple(j for j in range(7) if root(j)==root(7))
        yield absent,S
def forest(Sx=2,r=0,s=2):
    X,Y=zip(*PTS)
    d=[(-y if i==Sx+2 else 0,x if i==Sx+2 else 0) for i,(x,y) in enumerate(PTS)]
    d=restore(d)
    u=[int(i==r+2)-int(i==6) for i in range(7)]
    v=[int(i==s+2)-int(i==6) for i in range(7)]
    t=restore([(Q(-a*b,2*x),0) for x,a,b in zip(X,u,v)])
    assert all(4*(x*a+y*b)+2*h*z==0 for (x,y),(a,b),h,z in zip(PTS,t,u,v))
    names=tuple('x'+str(i) for i in range(10));ctx=fmpz_mpoly_ctx.get(names);gens=ctx.gens()
    C=[defaultdict(Q),defaultdict(Q)]
    for edges,S in cuts():
        k=tuple(sum(PTS[i][j] for i in S) for j in (0,1))
        p=tuple(sum(d[i][j] for i in S) for j in (0,1))
        q=tuple(sum(t[i][j] for i in S) for j in (0,1))
        C[0][edges]=4*pair(k,p)
        C[1][edges]=4*pair(k,q)+2*sum(u[i] for i in S)*sum(v[i] for i in S)
    from math import lcm
    D=[lcm(*(Q(v).denominator for v in tab.values())) for tab in C]
    fs=[sum((int(c*den)*prod(gens[k] for k in e) for e,c in tab.items()),ctx.constant(0)) for tab,den in zip(C,D)]
    # Compare the forest convention on a separate, already calibrated scalar arc.
    p,h=frame()
    raw=sum((2*dot(tuple(sum(p[i][k] for i in S) for k in range(11)),
                   tuple(sum(h[i][k] for i in S) for k in range(11)))*prod(gens[j] for j in e)
                   for e,S in cuts()),ctx.constant(0))
    assert raw==algebra(paths)[1]
    return names,fs,D
def moments():
    names,(X,V),D=forest();pivot=(0,1,4);wid=(4,3,3)
    xc,keep=factors(names,X,pivot);vc,_=factors(names,V,pivot)
    group=[min(j for j in range(3) if h<sum(wid[:j+1])) for h in keep]
    xc=lru_cache(maxsize=32)(xc)
    blocks={(i,j,k):vc(1,i,j,k) for i,j in [(0,0),(1,0),(0,1)] for k in range(2)}
    T=defaultdict(int);N=M=0
    for i in range(10):
        for j in range(10-i):
            controls()
            for k in range(10):
                pol=None
                for (a,b,c),pv in blocks.items():
                    h=i-a;r=j-b;t=k-c
                    if not pv or min(h,r,t)<0 or h+r>8 or t>8:continue
                    piece=comb(8,h)*comb(8-h,r)*xc(8,h,r,t)*pv
                    pol=piece if pol is None else pol+piece
                if not pol:continue
                N+=len(pol);M=max(M,len(pol));w=fac(i)*fac(j)*fac(k)
                for (a,b),v in projected(pol,group).items():T[i+j+a,k+b]+=w*v
    return T,D,N,M,[len(X),len(V)]
def screen3():
    from A0006_seven_markings import vec
    ctx=fmpz_mpoly_ctx.get(('A','B','C'));A,B,C=ctx.gens()
    cov=[[B+C,-C,-B],[-C,A+C,-A],[-B,-A,A+B]]
    p,dp,v,u,unused=external_waves()
    bar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    for j in range(5,10):bar=bar@G[j]
    chi=sl(vec({10:-1}))@sl(u[6])@(np.arange(32)*7%13-6)
    R=tuple(int(bar@g@chi) for g in G)
    pr=[w for w in u[:6] for _ in range(2)]+[u[6],R]
    group={i:g for g,path in enumerate(paths) for i in path}
    before={i:tuple(sum(p[k][a] for k in path[:j]) for a in range(11)) for path in paths for j,i in enumerate(path)}
    @cache
    def haf(m):
        if not m:return ctx.constant(1)
        b=m&-m;i=b.bit_length()-1
        return sum((dot(pr[i],pr[j])*cov[group[i//2]][group[j//2]]*haf(m^b^(1<<j))
                    for j in range(i+1,14) if m>>j&1),ctx.constant(0))
    W=ctx.constant(0);nz=0
    for i,j in combinations(range(14),2):
        z=dot(pr[i],before[i//2])*dot(pr[j],before[j//2])*haf(((1<<14)-1)^(1<<i)^(1<<j))
        W+=z;nz+=bool(z)
    assert W
    return {tuple(map(int,e)):int(c) for e,c in W.terms()},nz
def main():
    wall=time.perf_counter_ns();cpu=time.process_time_ns();W,nz=screen3()
    T,D,N,M,lens=moments();mid=time.perf_counter_ns();val=Q(0)
    for (ea,eb),z in T.items():
        a,b,c=ea+4,eb+3,27-ea-eb+3
        for (i,j,k),coef in W.items():
            val+=z*coef*rising(a,i)*rising(b,j)*rising(c,k)*radial(43,a+i,b+j,c+k)
    val*=-Q(840*9,64*fac(9)*D[0]**8*D[1]);assert val
    print(json.dumps(dict(bidegree=[8,3],scalar_flavour=2,paired_flavours=[0,2],forest_lengths=lens,
        scale=D,records=N,peak_group=M,path_sums=len(T),nonzero_pairs=nz,period=str(val),
        geometry_ns=mid-wall,wall_ns=time.perf_counter_ns()-wall,cpu_ns=time.process_time_ns()-cpu,
        peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()

