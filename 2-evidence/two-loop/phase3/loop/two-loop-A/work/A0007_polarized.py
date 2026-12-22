"""Polarized common integral tensors on arbitrary labelled theta routings.

All masses enter linearly into a topology-only two-forest table. The sample
transverse Gram is a mixed derivative (also well defined on repeated flavours).
"""
from A0007_horner import solve
from A0007_hermite import *
from A0006_primitive_cost import restore
from itertools import combinations_with_replacement
from hashlib import sha256

@cache
def cuts(route):
    edges=[]
    for path in route:
        nodes=(7,)+path+(8,)
        edges.extend(zip(nodes,nodes[1:]))
    result=[]
    for absent in combinations(range(len(edges)),3):
        L=list(range(9))
        def root(i):
            while i!=L[i]:i=L[i]
            return i
        for j,(a,b) in enumerate(edges):
            if j not in absent:L[root(a)]=root(b)
        if len({root(i) for i in range(9)})==2:
            S=tuple(i for i in range(7) if root(i)==root(7));result.append((absent,S))
    return result

@cache
def fs(route,masses):
    ctx=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(10)));d={}
    from math import lcm
    den=lcm(*(Q(m).denominator for m in masses))
    for e,S in cuts(route):
        c=masses[sum(1<<i for i in S)]
        if c:d[tuple(int(j in e) for j in range(10))]=int(c*den)
    return ctx.from_dict(d),den

def mass(h,u=None,v=None):
    X,Y=zip(*PTS)
    if u is None:
        H=[(-y*t,x*t) for x,y,t in zip(X,Y,h)]
        assert tuple(map(sum,zip(*H)))==(0,0)
    else:
        H=restore([(Q(-i*j,2*x),0) for i,j,x in zip(u,v,X)])
    m=[]
    for k in range(128):
        I=[i for i in range(7) if k>>i&1]
        x=sum(X[i] for i in I);y=sum(Y[i] for i in I)
        a=sum(H[i][0] for i in I);b=sum(H[i][1] for i in I)
        z=4*(x*a+y*b)
        if u is not None:z+=2*sum(u[i] for i in I)*sum(v[i] for i in I)
        m.append(z)
    return tuple(m)
@cache
def gram(r,s):
    U=lambda k:[int(i==k+2)-int(i==6) for i in range(7)]
    return mass(None,U(r),U(s))
@cache
def scal(j):
    h=circ((0,1,j+2));d=h[j+2]
    return mass([Q(v,d) for v in h])
def polynomial(route,S,J,rs):
    x,den=fs(route,mass(circ(S)))
    V,d=fs(route,gram(*rs))
    for j in J:
        y,s=fs(route,scal(j));V*=y;d*=s
    return x,V,den,d
def reference(route,X,V,n):
    P=X**n*V;out=defaultdict(int);w=len(route[0])+1;j=w+len(route[1])+1
    for e,c in P.terms():out[sum(e[:w]),sum(e[w:j])]+=int(c)*prod(fac(k) for k in e)
    return dict(out)
def runone(route,S,J,rs,degree=8,check=True):
    controls();start=time.perf_counter_ns();cpu=time.process_time_ns()
    X,V,dx,dv=polynomial(route,S,J,rs);n=degree-len(J)
    T,stage=solve(X,V,route,active=S,n=n)
    wall=time.perf_counter_ns()-start;cost=time.process_time_ns()-cpu
    tcheck=0
    if check:
        tcheck=1 if len(J)>1 else 2
        U,ss=solve(X,V,route,active=S,n=tcheck)
        assert U==reference(route,X,V,tcheck)
    signature=sha256(repr(sorted(T.items())).encode()).hexdigest()
    return dict(route=route,circuit=S,derivatives=J,gram=rs,scalar_degree=degree,
                universal_rows=stage['universal_rows'],open_terms=stage['open_polynomial_terms'],
                open_moments=len(T),small_checked_power=tcheck,sha256=signature,
                scale=str(dx**n*dv),cpu_ns=cost,wall_ns=wall,peak_RSS_bytes=memory())
def main():
    samples=[]
    routes=[ROUTE,((6,2,0),(5,3),(4,1)),((3,6,4),(0,1),(5,2))]
    specs=[((0,1,4),(0,2)),((2,4,6),(1,1)),((0,3,5),(1,3))]
    for order in (0,1,2):
        for k,r in enumerate(routes):
            S,rs=specs[k];J=(() if not order else ((k,) if order==1 else (k,(k+1)%4)))
            samples.append(runone(r,S,J,rs))
    print(json.dumps(samples,indent=2))
if __name__=='__main__':main()

