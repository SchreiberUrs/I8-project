"""Independent graph-polynomial construction plus matched seven-leg benchmarks."""
from A0009_soft_geometry import *
from A0007_horner import solve
from A0007_polarized import reference
def direct(row,ctx):
    a=ctx.gens();z=ctx.constant(0);total=[];sources=[];S=z;off=0
    for path in ROUTE:
        cur=zero;out=[z]*4;edges=a[off:off+len(path)+1];off+=len(edges);total.append(sum(edges,z))
        for j,h in enumerate(edges):
            S+=dot(cur,cur)*h;out=[v+k*h for v,k in zip(out,cur)]
            if j<len(path):cur=add(cur,row[path[j]])
        sources.append(out)
    A,B,C=total;L,M=(sub(v,sources[2]) for v in sources[:2]);U=A*B+B*C+C*A
    return U*S-(B+C)*dot(L,L)-(A+C)*dot(M,M)+2*C*dot(L,M)
def nonsoft(p,d):
    P=list(p);base=[(1,2),(2,-1),(-1,3),(3,1)]
    for j,i in enumerate(SOFT):P[i]=mat((1,0),base[j])
    P[5]=tuple(-sum(P[i][k] for i in range(7) if i!=5) for k in range(4))
    assert all(any(v) for v in P)
    assert all(any(sum(P[i][k] for i in range(7) if mask>>i&1) for k in range(4)) for mask in range(1,127))
    assert not any(dot(P[i],v[i]) for i in range(7) for v in d)
    return P
def run():
    p,d,u=frame();out=[]
    for tag,Q0 in [('soft',p),('nonsoft',nonsoft(p,d))]:
        controls();P=matrices(Q0,d);ctx=next(iter(P.values())).context()
        nodes=[zero]+unit+[mul(2,e) for e in unit]+[add(i,j) for i,j in combinations(unit,2)]
        for t in nodes:
            q=[tuple(v[a]+sum(j*ds[i][a] for j,ds in zip(t,d)) for a in range(4)) for i,v in enumerate(Q0)]
            expected=sum((v*prod(x**k for x,k in zip(t,e)) for e,v in P.items()),ctx.constant(0))
            assert expected==direct(q,ctx)
        X=P[unit[0]];V=P[add(unit[0],unit[2])]
        T,S=solve(X,V,ROUTE,active=(0,1,3),n=5)
        repeats=48;cpu=time.process_time_ns();wall=time.perf_counter_ns()
        for j in range(repeats):
            U,_=solve(X,V,ROUTE,active=(0,1,3),n=5);assert U==T
        ns=(time.process_time_ns()-cpu)//repeats;dt=(time.perf_counter_ns()-wall)//repeats
        ctrl,_=solve(X,V,ROUTE,active=(0,1,3),n=2);assert ctrl==reference(ROUTE,X,V,2)
        out.append(dict(model=tag,warm_repeats=repeats,checks=len(nodes),open=len(T),intermediate_terms=S['open_polynomial_terms'],
                    cpu_ns=ns,wall_ns=dt,signature=hashlib.sha256(repr(sorted(T.items())).encode()).hexdigest()))
    # For two soft markers in one hard gap: ordered term u1^a u2^b has
    # moment L^(a+b+2)/((a+1)(a+b+2)). This also tests the repeated-line limit.
    assert all(simplex(((0,1),),(a,b))==(a+1)*(a+b+2) for a,b in product(range(4),repeat=2))
    return dict(comparisons=out,small_direct_expansions=2,independent_twoforest_tests=30,ordered_gap_tests=16)
if __name__=='__main__':print(json.dumps(run(),indent=2))
