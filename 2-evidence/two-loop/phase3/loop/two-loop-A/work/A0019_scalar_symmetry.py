"""Count products with all identical normal scalar gravitons Bose symmetrized.

On the nine-plane, also average the simultaneous reflection interchanging the
two normal null lines and reversing tangent orientation. On the eight-plane
retain the single weight-minus-two connected component used for actual rows.
"""
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json
import sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primes,primitive
from A0013_pole_dimensions import weights,sym
from A0013_angular_transfer import controls
from A0019_four_scalar_counts import conv

ROOT=Path(__file__).resolve().parent
D=20
CASES=[(h,c,s) for h in range(6) for c in range(6-h) for s in range(0,6-h-c,2)]
def graded_powers(table,cap,p,degree=D):
    b=table[1].shape[1]
    z=np.zeros((cap+1,degree+1,b),dtype=np.int64)
    z[0,0]=1
    for n in range(1,cap+1):
        for k in range(1,n+1):
            for d,tr in enumerate(table[k][:degree//k+1]):
                j=k*d;z[n,j:]+=tr*z[n-k,:degree+1-j]
        z[n]=z[n]%p*pow(n,-1,p)%p
    return z

def shifted(a,j,n):
    v=np.zeros((n+1,a.shape[1]),dtype=np.int64)
    if j<=n:v[j:]=a[:n+1-j]
    return v

def calc(surface,twist,N,M,p,symmetric=False):
    rt=np.array([pow(primitive(N,p),k,p) for k in range(N)],dtype=np.int64)
    nm=np.array([pow(primitive(M,p),k,p) for k in range(M)],dtype=np.int64) if M>1 else np.ones(1,dtype=np.int64)
    grid=np.array([(*x,z) for x in combinations(range(int(surface==9),(N+1)//2),4)
                   for z in range((M+1)//2)],dtype=np.int16)
    out=np.zeros(len(CASES),dtype=np.int64)
    for offset in range(0,len(grid),640):
        controls();q=grid[offset:offset+640].astype(np.int64).T;X=q[:4];z=q[4];b=len(z)
        wt=(1+(z!=0)).astype(np.int64)
        if surface==8:
            wt=np.where(z,(nm[2*z%M]+nm[-2*z%M])%p,1)*(1+np.all(X!=0,axis=0))
        for i,x in enumerate(X):
            roots=([x] if surface==9 else [])+[x+y for y in X[:i]]+[x-y for y in X[:i]]
            for a in roots:wt=wt*(1-rt[a%N])%p*(1-rt[-a%N])%p
        ex=np.vstack((np.zeros(b,dtype=np.int64),X,-X)) if surface==9 else np.vstack((X,-X))
        H,C,S,K={},{},{},{}
        for k in range(1,8):
            n=D//k
            T=rt[k*ex%N]*((-1)**k if twist else 1)%p
            A=np.vstack((np.ones(b,dtype=np.int64),np.full(b,(-1)**k,dtype=np.int64))) if twist else np.vstack((nm[k*z%M],nm[-k*z%M]))
            if surface==8:A=np.vstack((np.ones(b,dtype=np.int64),A))
            if twist and not symmetric:
                # A transposed pair contributes one scalar factor evaluated on
                # g^(2k) and has twice the ordinary derivative degree.
                nk=D//(2*k);hs=sym(rt[2*k*ex%N],nk,p)
                K[k]=(hs-shifted(hs,2,nk))%p
            if k>5 and twist and not symmetric:continue
            h=sym(T,n+3,p);null=(h[:n+1]-shifted(h,2,n))%p
            if not twist or symmetric:K[k]=null
            if k>5:continue
            ev=np.vstack((T,A));V=ev.sum(axis=0)%p
            E=weights(ev,3,p);Et=weights(T,3,p);En=weights(A,len(A),p)
            h2,h3,h4,h5=(shifted(h,i,n) for i in (2,3,4,5))
            metric=(null*((V*V-E[2])%p)+h3*V-h[1:n+2]*V)%p
            metric[0]=(metric[0]+Et[2])%p
            extreme=(0 if k%2 else 2) if twist else (nm[2*k*z%M]+nm[-2*k*z%M])%p
            H[k]=metric if symmetric else (metric-null*extreme)%p
            form=np.zeros_like(null)
            for j in range(int(surface==9),4):
                for i in range(j+1):form+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*En[3-j]
            C[k]=(form-h2*E[3]+h3*E[2]-h4*V+h5)%p
            spin=(np.full(b,0 if k%2 else 2*(-1)**(k//2),dtype=np.int64) if twist else
                  (nm[k*z*pow(2,-1,M)%M]+nm[-k*z*pow(2,-1,M)%M])%p)
            for x in X:
                l=k*x*pow(2,-1,N);spin=spin*(rt[l%N]+rt[-l%N])%p
            S[k]=(((h[:n+1]-shifted(h,1,n))*V+h2-h[1:n+2])%p)*spin*((-1)**(k+1))%p
            if k==1:det=weights(T,surface,p)
        h,c,s=(graded_powers(table,5,p) for table in (H,C,S))
        scalar=graded_powers(K,4 if symmetric else 7,p,D//2 if twist and not symmetric else D)
        packet=[np.zeros((D+1,b),dtype=np.int64) for _ in range(6)]
        if symmetric:
            packet=[conv(scalar[4],v,p) for v in h]
        elif twist:
            for i in range(3):
                pair=np.zeros_like(packet[0]);pair[::2]=scalar[2+i]
                for a in range(6-2*i):
                    packet[2*i+a]=(packet[2*i+a]+conv(pair,h[a],p))%p
        else:
            for i in range(6):
                for j in range(i,6-i):
                    phase=nm[2*(i-j)*z%M]
                    if i!=j:phase=(phase+nm[2*(j-i)*z%M])%p
                    pair=conv(scalar[2+i],scalar[2+j],p)*phase%p
                    for a in range(6-i-j):
                        packet[i+j+a]=(packet[i+j+a]+conv(pair,h[a],p))%p
        conserved=s.copy()
        for j in range(1,surface+1):conserved[:,j:]+=(-1)**j*det[j]*s[:,:D+1-j]
        conserved%=p
        cs={}
        for k,(a,cc,ss) in enumerate(CASES):
            if (cc,ss) not in cs:cs[cc,ss]=conv(c[cc],conserved[ss],p)
            d=D-ss//2
            val=(packet[a][:d+1]*cs[cc,ss][d::-1]).sum(axis=0)%p
            out[k]+=int((val*wt%p).sum())%p
    return out%p*pow(N**4*M,-1,p)%p

def main():
    label=sys.argv[1];mode=label.removeprefix('sym-');symmetric=label!=mode;assert mode in ('nine','twist','eight')
    surface=8 if mode=='eight' else 9;twist=mode=='twist'
    base=json.loads((ROOT/('A0019-four-scalar-'+('eight' if surface==8 else 'physical')+'.json')).read_bytes())
    ceiling={tuple(r[:3]):r[3] for r in base['rows']}
    N=43;M=1 if twist else 17 if surface==8 else 15
    bound=max(ceiling[x] for x in CASES);v=np.zeros(len(CASES),dtype=object);mod=1;log=[];st=perf_counter()
    for p in primes(N*M):
        u=perf_counter();r=calc(surface,twist,N,M,p,symmetric)
        v+=mod*((r.astype(object)-v)*pow(mod,-1,p)%p);mod*=p
        log.append([p,perf_counter()-u])
        if mod>2*bound:break
    for k,case in enumerate(CASES):
        if 2*v[k]>mod:v[k]-=mod
        assert abs(v[k])<=ceiling[case] and (twist or v[k]>=0)
    N1=45;M1=1 if twist else M+2;pp=next(primes(N1*M1))
    assert np.array_equal(calc(surface,twist,N1,M1,pp,symmetric),v%pp)
    levels={n:sum(int(a) for x,a in zip(CASES,v) if sum(x)==n-4) for n in range(4,10)}
    assert levels[4]==(0 if surface==8 else 2 if symmetric else 6)
    print(json.dumps(dict(mode=label,grid=[N,M],extra_grid=[N1,M1,pp],signed_bound=bound,modulus=str(mod),
        primes_seconds=log,rows=[[*x,int(a)] for x,a in zip(CASES,v)],by_grade=levels,
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
