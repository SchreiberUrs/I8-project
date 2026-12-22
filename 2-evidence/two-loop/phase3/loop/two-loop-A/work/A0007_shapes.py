"""Time scalar-forest geometry over all eight seven-field theta shapes, the
upper scalar lines and the balanced lower arities at on-shell rational frames.
The lower-arity timings serve as workload calibrations for local Taylor tensors.
"""
from A0007_polarized import *
from A0007_census import routes
from ast import literal_eval
from math import lcm
def points(n):
    P=tuple(PTS[:n-1]);return P+(tuple(-sum(k) for k in zip(*P)),)
@cache
def cut_table(shape):
    n=sum(shape);edges=[];i=0
    for length in shape:
        ids=(n,)+tuple(range(i,i+length))+(n+1,);i+=length;edges.extend(zip(ids,ids[1:]))
    t=[]
    for absent in combinations(range(len(edges)),3):
        L=list(range(n+2))
        def root(j):
            while L[j]!=j:j=L[j]
            return j
        for j,(a,b) in enumerate(edges):
            if j not in absent:L[root(a)]=root(b)
        if len({root(j) for j in range(n+2)})==2:t.append((absent,tuple(j for j in range(n) if root(j)==root(n))))
    return t
def circuit(P,S):
    h=[0]*len(P)
    for j,i in enumerate(S):
        x,y=P[S[(j+1)%3]];a,b=P[S[(j+2)%3]];h[i]=x*b-y*a
    g=gcd(*h);return tuple(v//g for v in h)
def table(shape,S,J,mode):
    n=sum(shape);P=points(n);X,Y=zip(*P);N=n+3
    cx=fmpz_mpoly_ctx.get(tuple('s'+str(i) for i in range(N)))
    def poly(f):
        data={}
        for e,T in cut_table(shape):
            c=f(T)
            if c:data[tuple(int(i in e) for i in range(N))]=c
        den=lcm(*(Q(c).denominator for c in data.values()))
        return cx.from_dict({e:int(c*den) for e,c in data.items()})
    def long(h):
        return poly(lambda T:4*(sum(X[i] for i in T)*sum(-Y[i]*h[i] for i in T)
                              +sum(Y[i] for i in T)*sum(X[i]*h[i] for i in T)))
    def restore(R):
        a=-sum(x for x,y in R);b=-sum(y for x,y in R);d=X[0]*Y[1]-Y[0]*X[1]
        for j,v in enumerate((Q(X[1]*a+Y[1]*b,d),-Q(X[0]*a+Y[0]*b,d))):
            x,y=R[j];R[j]=(x-Y[j]*v,y+X[j]*v)
        return R
    h=circuit(P,S)
    if mode=='upper':
        k=circuit(P,(0,1,3));h=tuple(a+2*b for a,b in zip(h,k))
    u=[int(i==2)-int(i==n-1) for i in range(n)]
    v=[int(i==min(4,n-2))-int(i==n-1) for i in range(n)]
    H=restore([(Q(-a*b,2*x),0) for a,b,x in zip(u,v,X)])
    V=poly(lambda T:4*(sum(X[i] for i in T)*sum(H[i][0] for i in T)+sum(Y[i] for i in T)*sum(H[i][1] for i in T))
                      +2*sum(u[i] for i in T)*sum(v[i] for i in T))
    for j in J:V*=long(circuit(P,(0,1,2+j)))
    return long(h),V,tuple(i for i,k in enumerate(h) if k)
def one(shape,S,J,mode='lower',power=8):
    controls();cpu=time.process_time_ns();b=time.perf_counter_ns()
    i=0;r=[]
    for k in shape:r.append(tuple(range(i,i+k)));i+=k
    X,V,active=table(shape,S,J,mode)
    T,stage=solve(X,V,tuple(r),active=active,n=power-len(J))
    assert T
    return dict(shape=shape,degree=power,circuit=S,J=J,active=active,mode=mode,open=len(T),
                sha256=sha256(repr(sorted(T.items())).encode()).hexdigest(),cpu_ns=time.process_time_ns()-cpu,
                wall_ns=time.perf_counter_ns()-b,peak_RSS_bytes=memory())
def main():
    rows=[]
    for n,balanced in [(4,(2,1,1)),(5,(2,2,1)),(6,(2,2,2)),(7,(3,2,2))]:
        shapes=sorted(map(literal_eval,routes(n))) if n==7 else [balanced]
        for shape in shapes:
            for J in [(),(0,),(0,min(1,n-4))]:rows.append(one(shape,(0,1,min(4,n-2)),J))
            if n==7:rows.append(one(shape,(0,1,2),(),'upper',7))
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
