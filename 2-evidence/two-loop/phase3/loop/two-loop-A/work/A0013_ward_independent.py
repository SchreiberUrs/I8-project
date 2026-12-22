"""Independent aggregate replay by irreducible free-field strengths.
Use B5 Weyl determinants for the Weyl tensor, 4-form and RS curvature
instead of alternating kinetic and gauge resolutions. Compare both unweighted
and field-fugacity-weighted dimensions by valence over bounded integer CRT.
"""
from itertools import combinations,permutations
from pathlib import Path
from functools import cache
from math import prod
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primes,primitive
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
E=42;N=53;RHO=(9,7,5,3,1)
grid=np.array(list(combinations(range(1,(N+1)//2),5)),dtype=np.int16)
idx={tuple(v):i for i,v in enumerate(grid.tolist())}
perms=list(permutations(range(4)))
sgn={p:(-1)**sum(a>b for z,a in enumerate(p) for b in p[z+1:]) for p in perms}
def power_idx(k):
    kx=grid*k%N;pts=np.sort(np.minimum(kx,N-kx),axis=1)
    return np.array([idx[tuple(v)] for v in pts.tolist()],dtype=np.int32)
relabel={k:power_idx(k) for k in range(1,10)}

def field_tables(p,physical=False):
    w=primitive(N,p);root=np.array([pow(w,i,p) for i in range(N)],dtype=np.int64)
    n=len(grid);tables=np.zeros((3,22,n),dtype=np.int64)
    M=np.ones(n,dtype=np.int64);outer=np.zeros((12,n),dtype=np.int64);ghost=np.zeros((2,n),dtype=np.int64)
    for start in range(0,n,1024):
        q=slice(start,start+1024);X=grid[q].astype(np.int64).T;b=X.shape[1]
        for i,x in enumerate(X):
            for y in [x]+[x+z for z in X[:i]]+[x-z for z in X[:i]]:
                M[q]=M[q]*(1-root[y%N])%p*(1-root[-y%N])%p
        v=root[np.vstack((np.zeros((1,b),dtype=np.int64),X,-X))%N]
        h=np.zeros((24,b),dtype=np.int64);h[0]=1
        lam=np.zeros((12,b),dtype=np.int64);lam[0]=1
        for y in v:
            for j in range(1,len(h)):h[j]=(h[j]+y*h[j-1])%p
            for j in range(11,0,-1):lam[j]=(lam[j]+y*lam[j-1])%p
        spin=np.ones(b,dtype=np.int64)
        for x in X:
            a=x*((N+1)//2);spin=spin*(root[a%N]+root[-a%N])%p
        outer[:,q]=lam;ghost[:,q]=[lam[1],spin]
        @cache
        def sin(e):
            T=X*e*((N+1)//2)
            return (root[T%N]-root[(-T)%N])%p
        @cache
        def cofactor(tail):
            out=[]
            for row in range(5):
                ids=[i for i in range(5) if i!=row];det=np.zeros(b,dtype=np.int64)
                for perm in perms:
                    term=np.ones(b,dtype=np.int64)
                    for j,k in enumerate(perm):term=term*sin(tail[j])[ids[k]]%p
                    det+=sgn[perm]*term
                out.append(((-1)**row*det)%p)
            return np.asarray(out)
        def det(hi,tail):return (sin(hi)*cofactor(tail)).sum(axis=0)%p
        base=det(RHO[0],RHO[1:]);assert base.min()>0
        div=np.array([pow(int(v),-1,p) for v in base],dtype=np.int64)
        for d in range(22):
            def chi(first,tail):return det(RHO[0]+first,tuple(a+b for a,b in zip(RHO[1:],tail)))*div%p
            H=chi(2*d,(4,0,0,0)) if d>=2 else 0
            C=chi(2*d,(2,2,2,0)) if d>=1 else 0
            S=chi(2*d+1,(3,1,1,1)) if d>=1 else 0
            tables[:,d,q]=[(H+h[d+1]*lam[1]-(lam[2] if d==0 else 0))%p,
                        C,(S+h[d+1]*spin)%p] if d else [(h[1]*lam[1]-lam[2])%p,np.zeros(b,dtype=np.int64),h[1]*spin%p]
            if physical:
                tables[0,d,q]=H;tables[1,d,q]=C;tables[2,d,q]=S
        sin.cache_clear();cofactor.cache_clear()
    return tables,M,outer,ghost

def evaluate(p):
    fields,M,outer,ghost=field_tables(p)
    res=np.zeros((2,3,10),dtype=np.int64)
    for start in range(0,len(grid),1024):
        controls();q=slice(start,start+1024);b=len(grid[q])
        for f,fugs in enumerate(((1,1,1),(1,2,3))):
            waves={}
            for k in range(1,10):
                I=relabel[k][q];kmax=E//k
                Z=np.zeros((kmax+1,b),dtype=np.int64)
                for j in range(kmax+1):
                    d=j//2
                    if j%2:Z[j]=((-1)**(k+1)*pow(fugs[2],k,p)*fields[2,d,I])%p
                    else:Z[j]=(pow(fugs[0],k,p)*fields[0,d,I]+pow(fugs[1],k,p)*fields[1,d,I])%p
                waves[k]=Z
            G=np.zeros((10,E+1,b),dtype=np.int64);G[0,0]=1
            for n in range(1,10):
                for k in range(1,n+1):
                    for j,v in enumerate(waves[k]):
                        deg=k*j;G[n,deg:]+=v*G[n-k,:E+1-deg]
                G[n]=G[n]%p*pow(n,-1,p)%p
                def avg(x):return int(((x%p)*M[q]%p).sum())%p
                if n<=8:
                    res[f,0,n]+=avg(G[n,42]*ghost[0,q])
                    res[f,1,n]+=avg(G[n,41]*ghost[1,q])
                if n>=3:res[f,2,n]+=avg(sum((-1)**j*outer[j,q]*G[n,40-2*j] for j in range(12)))
    return res%p*pow(N**5,-1,p)%p

def main():
    controls();st=perf_counter();original=json.loads((ROOT/'A0013-form-ward-counts.json').read_bytes())
    expected=np.zeros((2,3,10),dtype=object)
    for n,h,c,s,tag,v in original['rows']:
        t=('vector','spin','action').index(tag)
        expected[0,t,n]+=v;expected[1,t,n]+=2**c*3**s*v
    bound=int(original['bound'])*3**9
    crt=np.zeros((2,3,10),dtype=object);product=1;receipts=[]
    for p in primes(N):
        local=perf_counter();val=evaluate(p)
        assert val.tolist()==(expected%p).tolist()
        crt+=product*((val.astype(object)-crt)*pow(product,-1,p)%p)
        product*=p;receipts.append([p,perf_counter()-local])
        if product>2*bound:break
    assert crt.tolist()==expected.tolist()
    print(json.dumps(dict(values=crt.tolist(),grid=N,regular_classes=len(grid),primes_and_seconds=receipts,
        modulus=str(product),absolute_bound=str(bound),seconds=perf_counter()-st,
        meaning='Dimensions at each arity. First index evaluates (H,C,psi) field fugacities at (1,1,1) or (1,2,3). Second index is local vector, local spin, conserved partial action. Basis of irreducible Spin(11) curvatures, with gauge images added only for the metric and RS field.'),indent=2))
if __name__=='__main__':main()
