"""Bounds on closed nine-plane counterterm ambiguities using four fixed normal graviton states.

At fixed m=4,...,10 the other <=6 fields have Bose/Fermi symmetry.
Calculate (i) TT/transverse/gamma-traceless letters on the null cone,
(ii) physical Ward letters, each with four scalar null momenta in two
symmetric pairs and all 9 conservation laws, and (iii) a conservative
quotient bound eliminating one scalar and dropping its null equation.
"""
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
import json
import sys
import physical_gravitino_cut
import numpy as np
from A0013_pole_dimensions import weights,sym
from A0012_physical_spin11 import primitive,primes
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent;D=20;CAP=6
HISTS=[(h,c,s) for h in range(7) for c in range(7-h) for s in range(0,7-h-c,2)]
def stats(chars,p):
    z=np.zeros((CAP+1,D+1,chars[1].shape[1]),dtype=np.int64);z[0,0]=1
    for n in range(1,CAP+1):
        for k in range(1,n+1):
            for d,v in enumerate(chars[k]):
                u=k*d;z[n,u:]+=v*z[n-k,:D+1-u]
        z[n]=z[n]%p*pow(n,-1,p)%p
    return z
def conv(a,b,p):
    x=np.zeros_like(a)
    for j in range(D+1):x[j:]+=a[j]*b[:D+1-j]
    return x%p
def calc(N,M,p,kind,surface=9):
    root=np.array([pow(primitive(N,p),k,p) for k in range(N)],dtype=np.int64)
    nr=np.array([pow(primitive(M,p),k,p) for k in range(M)],dtype=np.int64)
    grid=np.array([(*x,z) for x in combinations(range(int(surface==9),(N+1)//2),4) for z in range((M+1)//2)],dtype=np.int16)
    out=np.zeros((2,len(HISTS)),dtype=np.int64)
    for off in range(0,len(grid),640):
        controls();q=grid[off:off+640].astype(np.int64).T;X=q[:4];z=q[4];b=len(z)
        if surface==9:wt=(1+(z!=0)).astype(np.int64)
        else:
            wt=np.where(z,(nr[2*z%M]+nr[-2*z%M])%p,1)
            wt=wt*(1+np.all(X!=0,axis=0))%p
        for i,x in enumerate(X):
            for a in ([x] if surface==9 else [])+[x+y for y in X[:i]]+[x-y for y in X[:i]]:
                wt=wt*(1-root[a%N])%p*(1-root[-a%N])%p
        exp=np.vstack((np.zeros(b,dtype=np.int64),X,-X)) if surface==9 else np.vstack((X,-X))
        fields=[{} for k in range(3)]
        for k in range(1,CAP+1):
            n=D//k;T=root[k*exp%N];A=np.vstack((nr[k*z%M],nr[-k*z%M]))
            if surface==8:A=np.vstack((np.ones(b,dtype=np.int64),A))
            Vmat=np.vstack((T,A));V=Vmat.sum(axis=0)%p
            E=weights(Vmat,3,p);Et=weights(T,3,p);En=weights(A,len(A),p)
            H=(V*V-E[2])%p
            h=sym(T,n+3,p);S=(nr[k*z*pow(2,-1,M)%M]+nr[-k*z*pow(2,-1,M)%M])%p
            for x in X:S=S*(root[k*x*pow(2,-1,N)%N]+root[-k*x*pow(2,-1,N)%N])%p
            def dl(a,j):
                u=np.zeros((n+1,b),dtype=np.int64)
                if j<=n:u[j:]=a[:n+1-j]
                return u
            K=(h[:n+1]-dl(h,2))%p
            if kind=='slice':
                Hg=(K*(H-1)-dl(K,1)*V)%p
                Cg=(K*E[3]-dl(K,1)*E[2]+dl(K,2)*V-dl(K,3))%p
                Sg=((h[:n+1]-dl(h,1))*V%p*S-K*S)%p
            else:
                Hg=(K*H+dl(h,3)*V-h[1:n+2]*V)%p;Hg[0]=(Hg[0]+Et[2])%p
                Cg=np.zeros_like(K)
                for j in range(int(surface==9),4):
                    for i in range(j+1):
                        Cg+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*En[3-j]
                Cg=(Cg-dl(h,2)*E[3]+dl(h,3)*E[2]-dl(h,4)*V+dl(h,5))%p
                Sg=(((h[:n+1]-dl(h,1))*V+dl(h,2)-h[1:n+2])%p*S)%p
            for f,ch in zip(fields,(Hg,Cg,Sg*((-1)**(k+1))%p)):f[k]=ch
            if k==1:
                scalar=K
                conserve=weights(T,surface,p)
            if k==2:
                scalar2=conv(scalar,scalar,p);scalar2[::2]+=K
                scalar2=scalar2%p*pow(2,-1,p)%p
        H,C,S=(stats(f,p) for f in fields)
        sym4=conv(scalar2,scalar2,p)
        projected=sym4.copy()
        for i in range(1,surface+1):projected[i:]+=(-1)**i*conserve[i]*sym4[:D+1-i]
        elim=conv(scalar2,scalar,p)
        for row,scalar_kernel in enumerate((projected%p,elim)):
            marked=[conv(scalar_kernel,A,p) for A in H]
            coupled={}
            for ix,(a,c,s) in enumerate(HISTS):
                d=D-s//2
                if (c,s) not in coupled:coupled[c,s]=conv(C[c],S[s],p)
                val=(marked[a][:d+1]*coupled[c,s][d::-1]).sum(axis=0)%p
                out[row,ix]+=int((val*wt%p).sum())%p
    return out%p*pow(N**4*M,-1,p)%p
def main():
    kind=sys.argv[1];surface=int(sys.argv[2]) if len(sys.argv)>2 else 9;assert surface in (8,9);N,M=(43,17) if surface==8 else (43,15)
    limit=2*sum(748**(n-4)*comb(9*n+D,D) for n in range(4,11))
    a=np.zeros((2,len(HISTS)),dtype=object);mod=1;log=[];st=perf_counter()
    for p in primes(N*M):
        t=perf_counter();r=calc(N,M,p,kind,surface)
        a+=mod*((r.astype(object)-a)*pow(mod,-1,p)%p);mod*=p
        log.append([p,perf_counter()-t])
        if mod>limit:break
    assert all(0<=v<=limit//2 for v in a.flat)
    assert int(a[0,HISTS.index((0,0,0))])==(6 if surface==9 else 0)
    N1,M1=(45,19) if surface==8 else (45,17);pp=next(primes(N1*M1));assert np.array_equal(calc(N1,M1,pp,kind,surface),a%pp)
    totals={n:[sum(int(v) for x,v in zip(HISTS,row) if sum(x)==n-4) for row in a] for n in range(4,11)}
    print(json.dumps(dict(kind=kind,tangent_dimension=surface,external_normal_weight=-2 if surface==8 else 0,N=N,M=M,CRT_bound=str(limit//2),modulus=str(mod),
       additional_grid=[N1,M1,pp],primes_seconds=log,columns=['conserved_four','three_independent_upper'],
       by_grade=totals,rows=[[*x,int(v),int(w)] for x,v,w in zip(HISTS,*a)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
