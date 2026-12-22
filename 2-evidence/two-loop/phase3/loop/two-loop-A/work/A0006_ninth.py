"""The highest surviving two-forest power at bidegree (7,4).
Integrate 36 F_x^7 F_v^2, all two-explicit-shift slots and the other six Wick pairs.
"""
from A0006_reachable import waves,residue
from A0006_native_moments import *

def vforest(paths):
    q=waves()[2];wid=[len(p)+1 for p in paths]
    names=tuple('x'+str(i) for i in range(sum(wid)))
    ctx=fmpz_mpoly_ctx.get(names);edges=ctx.gens();off=0;ds=[];amt=[];ss=0
    for path in paths:
        row=edges[off:off+len(path)+1];off+=len(row);cur=(0,)*11
        src=[0]*11
        for j,x in enumerate(row):
            ss+=dot(cur,cur)*x;src=[a+b*x for a,b in zip(src,cur)]
            if j<len(path):cur=tuple(a+b for a,b in zip(cur,q[path[j]]))
        amt.append(sum(row));ds.append(src)
    A,B,C=amt;d=[a-b for a,b in zip(ds[0],ds[2])];h=[a-b for a,b in zip(ds[1],ds[2])]
    F=(A*B+A*C+B*C)*ss-(B+C)*dot(d,d)-(A+C)*dot(h,h)+2*C*dot(d,h)
    assert all(max(e)==1 and sum(e)==3 for e,v in F.terms())
    return F
def ninth():
    from functools import lru_cache
    names,X=algebra(paths);V=vforest(paths)
    wid=(4,3,3);pivot=(0,1,4)
    xc,keep=factors(names,X,pivot);vc,_=factors(names,V,pivot)
    group=[min(j for j in range(3) if h<sum(wid[:j+1])) for h in keep]
    xc=lru_cache(maxsize=36)(xc)
    blocks={(i,j,k):comb(2,i)*comb(2-i,j)*vc(2,i,j,k)
            for i in range(3) for j in range(3-i) for k in range(3)}
    blocks={e:p for e,p in blocks.items() if p}
    T=defaultdict(int);N=peak=0
    for i in range(10):
        for j in range(10-i):
            controls()
            for k in range(10):
                poly=None
                for (a,b,c),pv in blocks.items():
                    h=i-a;r=j-b;t=k-c
                    if min(h,r,t)<0 or h+r>7 or t>7:continue
                    piece=comb(7,h)*comb(7-h,r)*xc(7,h,r,t)*pv
                    poly=piece if poly is None else poly+piece
                if not poly:continue
                N+=len(poly);peak=max(peak,len(poly));w=fac(i)*fac(j)*fac(k)
                for (a,b),v in projected(poly,group).items():
                    T[i+j+a,k+b]+=w*v
    return T,N,peak,len(V)
def wick():
    ctx=fmpz_mpoly_ctx.get(('A','B','C'));A,B,C=ctx.gens()
    cov=[[B+C,-C,-B],[-C,A+C,-A],[-B,-A,A+B]]
    p,_,_,u,R=waves();pr=[w for w in u[:6] for _ in range(2)]+[u[-1],R[0]]
    group={i:g for g,path in enumerate(paths) for i in path}
    before={i:tuple(sum(p[k][a] for k in path[:j]) for a in range(11)) for path in paths for j,i in enumerate(path)}
    @cache
    def haf(m):
        if not m:return ctx.constant(1)
        b=m&-m;i=b.bit_length()-1
        return sum((dot(pr[i],pr[j])*cov[group[i//2]][group[j//2]]*haf(m^b^(1<<j))
                    for j in range(i+1,14) if m>>j&1),ctx.constant(0))
    W=ctx.constant(0);nz=0
    for i in range(14):
        for j in range(i+1,14):
            c=dot(pr[i],before[i//2])*dot(pr[j],before[j//2])
            if c:
                q=c*haf(((1<<14)-1)^(1<<i)^(1<<j));W+=q;nz+=bool(q)
    assert W
    return {tuple(map(int,e)):int(c) for e,c in W.terms()},nz
def main():
    start=time.perf_counter_ns();cpu=time.process_time_ns()
    T,N,M,V=ninth();geo=time.perf_counter_ns()-start;W,nz=wick()
    val=Q(0)
    for (ea,eb),z in T.items():
        a,b,c=ea+4,eb+3,27-ea-eb+3
        for (i,j,k),coef in W.items():
            val+=z*coef*rising(a,i)*rising(b,j)*rising(c,k)*radial(43,a+i,b+j,c+k)
    val*=-Q(840*comb(9,2),64*fac(9));assert val
    print(json.dumps(dict(bidegree=[7,4],power=9,transverse_forest_terms=V,records=N,peak_group=M,
        path_sums=len(T),moment_checksum=str(sum(T.values())),nonzero_pairs=nz,screen_terms=len(W),
        period=str(val),geometry_ns=geo,wall_ns=time.perf_counter_ns()-start,
        cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()

