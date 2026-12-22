"""Close the rank-one mixed-Hessian equation on the regular slice and evaluate its integer row."""
from double_poisson_unisolvent import VAR,sites
from clebsch_jet_probe import np,inds,cuts,dual,sgn,pairs,Jets,dense,upper_graphs,source_graphs,plan_function
from functools import cache
from itertools import product
from math import prod
from random import Random
P=1009
def add(w,i,j):
    z=list(w);z[i]+=1;z[j]+=1;return tuple(z)
@cache
def expo(I):return tuple(I.count(j) for j in range(4))
@cache
def program():
    steps=[]
    for n in range(1,7):
        for I in inds(n):
            w=expo(I);terms=[]
            for X,Y,m in cuts(I):
                l,r=expo(X),expo(Y)
                if X and Y:terms.extend(((m,add(l,0,3),add(r,2,1)),(-m,add(l,0,1),add(r,2,3))))
            steps.append((add(w,2,3),terms))
    return steps
def sample_rows(n,first):
    return [tuple((v,c) for v in range(len(VAR)) if (c:=rng.randint(-1,1))) for rng in (Random(28391+2311*j) for j in range(first,first+n))]
def raw(rows):
    n=len(rows);zero=np.zeros(n,dtype=object);one=np.ones(n,dtype=object)
    F={w:zero.copy() for w in VAR}
    for i,row in enumerate(rows):
        for j,a in row:F[VAR[j]][i]=a
    F.update({(1,1,0,0):one,(1,0,0,1):zero,(0,1,1,0):zero,(0,0,1,1):zero})
    for w,terms in program():
        z=zero.copy()
        for m,l,r in terms:z+=m*F[l]*F[r]
        F[w]=z
    R=[]
    for d in range(7):
        z=np.zeros((n,len(inds(d)),6),dtype=object)
        for k,I in enumerate(inds(d)):
            for j,(a,b) in enumerate(pairs):
                if a%2!=b%2:z[:,k,dual[j]]=int(sgn[j])*(1 if a%2==0 else -1)*F[add(expo(I),a,b)]
        R.append(z)
    return R
@cache
def specs():
    def profile(g):
        deg,r,*_=plan_function()(tuple(g));return tuple(deg),r
    A=sorted(set(profile(g) for g in upper_graphs().reshape(-1,12)))
    S,w=source_graphs();s=profile(S[0][:4]);q={}
    for v,g in zip(w,S):
        if v:
            r=profile([i-3 for i in g[4:]]);q[r]=q.get(r,0)+abs(v)
    return A,s,q
def limit(R):
    m=[max(1,int(abs(z).max())) for z in R]
    def ctl(s,endpoint=False):
        D,r=s;return 4**(2*len(D))*prod(m[d] for d in D)*m[r]*(6*m[0] if endpoint else 1)
    a,s,q=specs()
    return max(max(ctl(k,True) for k in a),6*ctl(s)*sum(v*ctl(r) for r,v in q.items()))
def evaluate(R,p):
    J=object.__new__(Jets);J.n=len(R[0]);J.prime=p;J.tensor={};J.end={};J.components=[{} for _ in range(6)]
    z=[np.asarray(a%p if p else a,dtype=np.int64) for a in R]
    for d,t in enumerate(z):
        if d<=5:
            k=np.zeros((J.n,4,4)+(4,)*d,dtype=float)
            for j,(a,b) in enumerate(pairs):
                w=dense(t[:,:,j],d);k[:,a,b]=w;k[:,b,a]=(-w)%p if p else -w
            J.tensor[d]=k
        if d>=2:
            q=-np.einsum('nsi,ni->ns',t,z[0][:,0,dual]*sgn)
            J.end[d]=dense(q%p if p else q,d).astype(float)
            for j in range(6):J.components[j][d]=dense(t[:,:,j],d).astype(float)
    G=upper_graphs().reshape(-1,12);A=np.array([J.value(g,J.end) for g in G]).T
    S,W=source_graphs();left=np.array([J.value(S[0][:4],q) for q in J.components]).T;y=np.zeros(J.n,np.int64)
    for w,g in zip(W,S):
        if not w:continue
        right=np.array([J.value([i-3 for i in g[4:]],q) for q in J.components]).T
        z=(left*right[:,dual]*sgn).sum(axis=1)
        if p:y=(y+(w%p)*(z%p))%p
        else:y+=w*z
    return np.column_stack((A,y))
def exact(R):
    from lagrangian_exact_detector import primes
    b=limit(R)
    if b<2**52:return evaluate(R,0).astype(object),0
    m=1;A=np.zeros((len(R[0]),788),dtype=object)
    for i,p in enumerate(primes()):
        a=evaluate(R,p);A+=m*np.asarray((a-np.asarray(A%p,np.int64))*pow(m,-1,p)%p,dtype=object);m*=p
        if m>2*b:break
    A=np.where(2*A>m,A-m,A);assert int(abs(A).max())<=b
    return A,i+1
if __name__=='__main__':
    from clebsch_upper_projection import Projection,pivots
    from time import monotonic
    import sys
    n=int(sys.argv[1]);A=[];start=monotonic()
    for i in range(0,n,12):
        R=raw(sample_rows(min(12,n-i),i));a,crt=exact(R)
        assert np.array_equal(np.asarray(a%P,np.int64),evaluate(R,P));A.append(np.asarray(a%P,np.int64))
    A=np.vstack(A);b,u=Projection(P).project(A[:,:-1]);p=pivots(np.column_stack((b,u,A[:,-1])),P)[0]
    print('regular mixed slice',n,'raw rank',len(pivots(A[:,:-1],P)[0]),'comparison',len(p),'adds source',430 in p,'last bit bound',limit(R).bit_length(),'CRT rounds',crt,'time',round(monotonic()-start,1))

