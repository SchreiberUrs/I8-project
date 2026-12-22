"""Counts for a tangent scalar tester at rank m and its maximal-minor error.

'body' sums physical spectator jets on the m-plane and four symmetric
two-soft scalar slots. 'ideal' sums generators of the maximal-minor ideal
times unrestricted null-slice spectator jets one degree m lower, with
the sign and distinguished labels of the exterior standard representation.
"""
from itertools import combinations,product
from math import comb,lcm
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from A0013_angular_transfer import controls
from A0019_scalar_symmetry import graded_powers,shifted
ROOT=Path(__file__).resolve().parent
CASES=[(a,c,s) for a in range(6) for c in range(6-a) for s in range(0,6-a-c,2) if a+c+s>=2]
def con(a,b,p):
    y=np.zeros_like(a)
    for i in range(len(a)):y[i:]+=a[i]*b[:len(a)-i]
    return y%p
def factor(dim,flip,order,p):
    negative=bool(flip and dim%2==0)
    rank=(dim//2)-negative
    root=np.array([pow(primitive(order,p),i,p) for i in range(order)],dtype=np.int64) if rank else np.ones(1,dtype=np.int64)
    start=int(dim%2==1 or negative)
    points=list(combinations(range(start,(order+1)//2),rank)) if rank else [()]
    def weight(X):
        n=X.shape[1];w=np.ones(n,dtype=np.int64)
        if dim%2==0 and not negative:w*=1+np.all(X!=0,axis=0)
        for i,x in enumerate(X):
            short=[2*x] if negative else [x] if dim%2 else []
            for y in short+[x+a for a in X[:i]]+[x-a for a in X[:i]]:
                w=w*(1-root[y%order])%p*(1-root[-y%order])%p
        return w
    def vector(X,k):
        b=X.shape[1];u=np.ones((1,b),dtype=np.int64)
        both=root[k*np.vstack((X,-X))%order] if rank else np.empty((0,b),dtype=np.int64)
        if dim%2:
            return np.vstack((both,u))*((-1)**k if flip else 1)%p
        return np.vstack((both,u,(-1)**k*u)) if negative else both
    def rotations(X,k):
        sp=np.ones(X.shape[1],dtype=np.int64)
        for x in X:
            y=k*x*pow(2,-1,order);sp=sp*(root[y%order]+root[-y%order])%p
        if dim%2 and flip and k%2==0:sp=sp*(-1)**(rank*(k//2))%p
        return sp
    return rank,points,weight,vector,rotations

def adam_sign(table):
    return {k:v*((-1)**(k+1)) for k,v in table.items()}

def select_bounds(fields,j):
    return [q for q in product(*[range(min(n,j)+1) for n in fields]) if sum(q)==j]

def evaluate(m,par,grid,p,mode):
    e=9-m;orders=grid
    parts=[factor(d,b,o,p) for d,b,o in zip((m,e,2),par,orders)]
    pts=np.array([sum((tuple(v) for v in item),()) for item in product(*(q[1] for q in parts))],dtype=np.int16)
    D=20 if mode=='body' else 20-m
    out=np.zeros(len(CASES),dtype=np.int64)
    start_dim=0 if mode=='ideal' else 2
    for off in range(0,len(pts),512):
        controls();allx=pts[off:off+512].astype(np.int64).T;b=allx.shape[1]
        X=[];n0=0;wt=np.ones(b,dtype=np.int64)
        for rank,_,we,_,_ in parts:
            Xi=allx[n0:n0+rank];X.append(Xi);wt=wt*we(Xi)%p;n0+=rank
        if mode=='ideal' and par[0]:wt=-wt
        letter=[{} for _ in range(4)]
        for k in range(1,6):
            n=D//k;T,B,N=[q[3](Xi,k) for q,Xi in zip(parts,X)]
            A=np.vstack((B,N));ev=np.vstack((T,A));V=ev.sum(axis=0)%p
            E=weights(ev,3,p);Et=weights(T,3,p);En=weights(A,3,p);h=sym(T,n+3,p)
            h1,h2,h3,h4,h5=[shifted(h,j,n) for j in range(1,6)];K=(h[:n+1]-h2)%p
            sp=np.ones(b,dtype=np.int64)
            for q,Xi in zip(parts,X):sp=sp*q[4](Xi,k)%p
            # Each even-dimensional reflected component has singles +1,-1.
            # The odd factor has one single with its determinant sign.
            neg=sum(par);nsingles=1+2*sum(v for a,v in zip((m,e,2),par) if a%2==0)
            if neg:
                sp=sp*(0 if k%2 else 2**((nsingles-1)//2)*(-1)**((k//2)*(neg//2)))%p
            if mode=='body':
                H=(K*((V*V-E[2])%p)+h3*V-h[1:n+2]*V)%p;H[0]=(H[0]+Et[2])%p
                C=np.zeros_like(K)
                for j in range(4):
                    for i in range(j+1):C+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*En[3-j]
                C=(C-h2*E[3]+h3*E[2]-h4*V+h5)%p
                S=((h[:n+1]-h1)*V+h2-h[1:n+2])%p*sp%p
            else:
                H=(K*((V*V-E[2]-1)%p)-shifted(K,1,n)*V)%p
                C=(K*E[3]-shifted(K,1,n)*E[2]+shifted(K,2,n)*V-shifted(K,3,n))%p
                S=(((h[:n+1]-h1)*V-K)%p)*sp%p
            mark=K.copy();mark[:start_dim]=0
            for f,tr in zip(letter,(mark,H,C,S*((-1)**(k+1)))):f[k]=tr
            if k==1:det=weights(T,m,p)
        normal=[graded_powers(f,cap,p,D) for f,cap in zip(letter,(4,5,5,5))]
        reverse=[graded_powers(adam_sign(f),cap,p,D) for f,cap in zip(letter,(4,5,5,5))] if mode=='ideal' else []
        tables={}
        for ix,(a,c,s) in enumerate(CASES):
            n=4+a+c+s
            if n-1<m:continue
            hists=(4,a,c,s);degree=D-s//2
            if mode=='body':
                selections=[hists]
            else:
                j=n-1-m;selections=select_bounds(hists,j)
            for opt in selections:
                keys=[]
                for i,(z,k) in enumerate(zip(hists,opt)):
                    key=(i,z,k)
                    if key not in tables:
                        P=normal[i][k]
                        if z!=k:P=con(P,reverse[i][z-k],p)
                        if i==0:
                            F=P.copy()
                            for g in range(1,m+1):F[g:]+=(-1)**g*det[g]*P[:D+1-g]
                            P=F%p
                        tables[key]=P
                    keys.append(key)
                left=tuple(keys[:2]);right=tuple(keys[2:])
                for u in (left,right):
                    if u not in tables:tables[u]=con(tables[u[0]],tables[u[1]],p)
                v=(tables[left][:degree+1]*tables[right][degree::-1]).sum(axis=0)%p
                out[ix]+=int((v*wt%p).sum())%p
    return out%p*pow(prod_small([o**q[0] for o,q in zip(orders,parts)]),-1,p)%p

def prod_small(a):
    x=1
    for y in a:x*=y
    return x

def main():
    m=int(sys.argv[1]);mode=sys.argv[2];a,b=map(int,sys.argv[3]);par=(a,b,a^b)
    assert mode in ('body','ideal') and 3<=m<=8
    D=20 if mode=='body' else 20-m
    # The tangent Laurent bound is D+2*5+m. The other exponents
    # are at most 2*5+rank-root contributions; choose odd orders above.
    grid=(41,19,15);grid2=(43,23,17)
    bounds=[748**sum(x)*comb(m*(4+sum(x))+D,D)*comb(9,4) for x in CASES]
    prior=ROOT/f'A0020-flag-{m}-{mode}-00.json'
    if any(par) and prior.is_file():
        row=json.loads(prior.read_bytes())['rows']
        bound=max(abs(v[3]) for v in row)
    else:bound=max(bounds)
    st=perf_counter();out=np.zeros(len(CASES),dtype=object);mod=1;log=[]
    order=lcm(*(o for o,d,f in zip(grid,(m,9-m,2),par) if d//2-int(f and d%2==0)))
    for p in primes(order):
        u=perf_counter();z=evaluate(m,par,grid,p,mode)
        out+=mod*((z.astype(object)-out)*pow(mod,-1,p)%p);mod*=p;log.append([p,perf_counter()-u])
        if mod>2*bound:break
    for i in range(len(out)):
        if 2*out[i]>mod:out[i]-=mod
        assert abs(out[i])<=bound
    o2=lcm(*(o for o,d,f in zip(grid2,(m,9-m,2),par) if d//2-int(f and d%2==0)))
    pp=next(primes(o2));assert np.array_equal(out%pp,evaluate(m,par,grid2,pp,mode))
    by={n:sum(int(v) for x,v in zip(CASES,out) if sum(x)==n-4) for n in range(6,10)}
    print(json.dumps(dict(m=m,mode=mode,parity=par,grid=grid,extra_grid=[*grid2,pp],bound=str(bound),modulus=str(mod),
        primes_seconds=log,rows=[[*x,int(v)] for x,v in zip(CASES,out)],by_grade=by,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
