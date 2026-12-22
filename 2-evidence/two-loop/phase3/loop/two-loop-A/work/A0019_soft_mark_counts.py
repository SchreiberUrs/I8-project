"""Alternative marked gravitons lying in a tangent Witt pair.

Only the four marked momenta lie in their seven-space complement. Any
generic four momenta can be moved there. A genuine tangent graviton has
two powers of its own momentum in an independent free curvature lift.
"""
from itertools import combinations
from math import comb
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0019_four_scalar_counts import ROOT,D,stats,conv
from A0013_pole_dimensions import weights,sym
from A0012_physical_spin11 import primitive,primes
from A0013_angular_transfer import controls
CASES=[(h,c,s) for h in range(6) for c in range(6-h) for s in range(0,6-h-c,2) if h+c+s>=3]
def calc(N,L,M,p):
    roots=[np.array([pow(primitive(v,p),k,p) for k in range(v)],dtype=np.int64) for v in (N,L,M)]
    rt,lt,nt=roots
    grid=np.array([(*x,y,z) for x in combinations(range(1,(N+1)//2),3) for y in range((L+1)//2) for z in range((M+1)//2)],dtype=np.int16)
    out=np.zeros((2,len(CASES)),dtype=np.int64)
    for off in range(0,len(grid),640):
        controls();q=grid[off:off+640].astype(np.int64).T;X=q[:3];y,z=q[3:5];b=len(z)
        wt=(1+(z!=0))*(1+(y!=0));wt=wt.astype(np.int64)
        for i,x in enumerate(X):
            for a in [x]+[x+t for t in X[:i]]+[x-t for t in X[:i]]:
                wt=wt*(1-rt[a%N])%p*(1-rt[-a%N])%p
        exp=np.vstack((np.zeros(b,dtype=np.int64),X,-X))
        fields=[{} for k in range(3)]
        for k in range(1,7):
            n=D//k;T7=rt[k*exp%N]
            A=np.vstack((lt[k*y%L],lt[-k*y%L]));B=np.vstack((nt[k*z%M],nt[-k*z%M]))
            T=np.vstack((T7,A));Vmat=np.vstack((T,B));V=Vmat.sum(axis=0)%p
            E=weights(Vmat,3,p);Et=weights(T,3,p);En=weights(B,2,p)
            H=(V*V-E[2])%p;h=sym(T,n+3,p)
            S=(nt[k*z*pow(2,-1,M)%M]+nt[-k*z*pow(2,-1,M)%M])*(lt[k*y*pow(2,-1,L)%L]+lt[-k*y*pow(2,-1,L)%L])%p
            for x in X:S=S*(rt[k*x*pow(2,-1,N)%N]+rt[-k*x*pow(2,-1,N)%N])%p
            def dl(a,j):
                u=np.zeros((n+1,b),dtype=np.int64)
                if j<=n:u[j:]=a[:n+1-j]
                return u
            K=(h[:n+1]-dl(h,2))%p
            Hg=(K*H+dl(h,3)*V-h[1:n+2]*V)%p;Hg[0]=(Hg[0]+Et[2])%p
            Cg=np.zeros_like(K)
            for j in (1,2,3):
                for i in range(j+1):Cg+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*En[3-j]
            Cg=(Cg-dl(h,2)*E[3]+dl(h,3)*E[2]-dl(h,4)*V+dl(h,5))%p
            Sg=(((h[:n+1]-dl(h,1))*V+dl(h,2)-h[1:n+2])%p*S)%p
            for f,ch in zip(fields,(Hg,Cg,Sg*((-1)**(k+1))%p)):f[k]=ch
            if k in (1,2):
                s7=sym(T7,n,p);K7=(s7-dl(s7,2))%p;K7[:2]=0
                if k==1:scalar=K7;conserve=weights(T,9,p)
                else:
                    scalar2=conv(scalar,scalar,p);scalar2[::2]+=K7
                    scalar2=scalar2%p*pow(2,-1,p)%p
        H,C,S=(stats(f,p) for f in fields)
        sym4=conv(scalar2,scalar2,p);projected=sym4.copy()
        for i in range(1,10):projected[i:]+=(-1)**i*conserve[i]*sym4[:D+1-i]
        for row,sk in enumerate((projected%p,conv(scalar2,scalar,p))):
            marked=[conv(sk,X,p) for X in H];fam={}
            for ix,(a,c,s) in enumerate(CASES):
                d=D-s//2
                if (c,s) not in fam:fam[c,s]=conv(C[c],S[s],p)
                v=(marked[a][:d+1]*fam[c,s][d::-1]).sum(axis=0)%p
                out[row,ix]+=int((v*wt%p).sum())%p
    return out%p*pow(N**3*L*M,-1,p)%p
def main():
    g=(39,33,13);limit=2*sum(748**(n-4)*comb(9*n+D,D) for n in range(7,10))
    a=np.zeros((2,len(CASES)),dtype=object);mod=1;rec=[];st=perf_counter()
    import math
    for p in primes(math.lcm(*g)):
        t=perf_counter();v=calc(*g,p)
        a+=mod*((v.astype(object)-a)*pow(mod,-1,p)%p);mod*=p;rec.append([p,perf_counter()-t])
        if mod>limit:break
    assert all(0<=v<=limit//2 for v in a.flat)
    g1=(41,35,15);pp=next(primes(math.lcm(*g1)));assert np.array_equal(calc(*g1,pp),a%pp)
    totals={n:[sum(int(v) for x,v in zip(CASES,row) if sum(x)==n-4) for row in a] for n in range(7,10)}
    print(json.dumps(dict(grid=g,extra_grid=[*g1,pp],bound=str(limit//2),modulus=str(mod),primes_seconds=rec,
      columns=['four_soft_conserved_character','three_soft_independent_bound'],by_grade=totals,
      rows=[[*x,int(v),int(w)] for x,v,w in zip(CASES,*a)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
