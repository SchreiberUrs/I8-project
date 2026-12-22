"""Multiplicity-aware D0 pole tomography on lower ordinary field histograms.
Compare independent plane and ambient field-strength representations after
statistics and momentum conservation. Use connected and disconnected Weyl
averages separately. All dimensions use unambiguous bounded integer CRT.
"""
from itertools import combinations
from math import comb,prod,factorial
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primes,primitive
from A0012_plane_action_dims import CASES
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent;D=20;CAP=9

def weights(values,cap,p):
    n=values.shape[1];z=np.zeros((cap+1,n),dtype=np.int64);z[0]=1
    for v in values:
        for j in range(cap,0,-1):z[j]=(z[j]+v*z[j-1])%p
    return z

def sym(values,nmax,p):
    z=np.zeros((nmax+1,values.shape[1]),dtype=np.int64);z[0]=1
    for v in values:
        for j in range(1,nmax+1):z[j]=(z[j]+v*z[j-1])%p
    return z

def stats(chars,p):
    Z=np.zeros((CAP+1,D+1,chars[1].shape[1]),dtype=np.int64);Z[0,0]=1
    for n in range(1,CAP+1):
        for k in range(1,n+1):
            for d,tr in enumerate(chars[k]):
                u=k*d;Z[n,u:]+=tr*Z[n-k,:D+1-u]
        Z[n]=Z[n]%p*pow(n,-1,p)%p
    return Z

def calc(surface,N,M,p,stationary=False):
    ambient=surface=='ambient';twist=surface=='twist'
    rank=5 if ambient else 4
    T=np.asarray([pow(primitive(N,p),j,p) for j in range(N)],dtype=np.int64)
    U=np.asarray([pow(primitive(M,p),j,p) for j in range(M)],dtype=np.int64) if M>1 else np.asarray([1])
    vals=range((M+1)//2) if surface=='plane' else [0]
    grid=np.asarray([(*x,z) for x in combinations(range(1,(N+1)//2),rank) for z in vals],dtype=np.int16)
    total=np.zeros((2,len(CASES)),dtype=np.int64)
    for offset in range(0,len(grid),1024):
        controls();Xz=grid[offset:offset+1024].astype(np.int64).T
        X=Xz[:rank];z=Xz[rank];b=len(z)
        measure=(1+(z!=0)).astype(np.int64)
        for i,x in enumerate(X):
            for y in [x]+[x+y0 for y0 in X[:i]]+[x-y0 for y0 in X[:i]]:
                measure=measure*(1-T[y%N])%p*(1-T[-y%N])%p
        ex=np.vstack((np.zeros((1,b),dtype=np.int64),X,-X))
        raw=[{} for _ in range(4)]
        for k in range(1,CAP+1):
            tangent=T[k*ex%N]*((-1)**k if twist else 1)%p
            empty=np.zeros((0,b),dtype=np.int64)
            normal=empty if ambient else np.vstack((np.ones(b,dtype=np.int64),np.ones(b,dtype=np.int64)*(-1)**k)) if twist else np.vstack((U[k*z%M],U[-k*z%M]))
            ev=np.vstack((tangent,normal));V=ev.sum(axis=0)%p
            ext=weights(ev,4,p);et=weights(tangent,3,p);en=weights(normal,2,p)
            hs=sym(tangent,D//k+3,p)
            spin=np.ones(b,dtype=np.int64)
            for x in X:
                a=k*x*((N+1)//2);spin=spin*(T[a%N]+T[-a%N])%p
            if twist:spin=spin*(0 if k%2 else 2*(-1)**(k//2))%p
            elif not ambient:
                a=k*z*((M+1)//2);spin=spin*(U[a%M]+U[-a%M])%p
            nmax=D//k
            raw[0][k]=hs[:nmax+1]*((V*V-ext[2])%p)%p
            raw[1][k]=hs[:nmax+1]*(V*spin%p)*((-1)**(k+1))%p
            # Formal F is counted at one momentum unit on the underlying C slot.
            form=np.zeros((nmax+1,b),dtype=np.int64);form[1:]=hs[:nmax]*ext[4]%p
            raw[2][k]=form
            W=np.zeros_like(form)
            for t in range(1 if not ambient else 3,4):
                j=3-t
                for a in range(t+1):
                    W+=(-1)**a*(hs[a:a+nmax+1]*et[t-a]%p)*en[j]
            raw[3][k]=W%p
            if stationary:
                def delayed(j):
                    z=np.zeros_like(form)
                    if j<=nmax:z[j:]=hs[:nmax+1-j]
                    return z
                h2,h3,h4,h5=(delayed(j) for j in (2,3,4,5))
                H=(V*V-ext[2])%p;spinor=V*spin%p
                raw[0][k]=(raw[0][k]-h2*H+h3*V)%p
                raw[1][k]=((hs[:nmax+1]-delayed(1))*spinor+h2*spin)%p*((-1)**(k+1))
                corr=(-h2*ext[3]+h3*ext[2]-h4*V+h5)%p
                raw[2][k]=(hs[:nmax+1]*ext[3]+corr)%p
                raw[3][k]=(raw[3][k]+corr)%p
            assert not np.any(raw[3][k][0])
            if k==1:conserve=weights(tangent,tangent.shape[0],p)
        H,psi,F,W=[stats(ch,p) for ch in raw]
        P=psi.copy()
        for j in range(1,len(conserve)):P[:,j:]+=(-1)**j*conserve[j]*psi[:,:D+1-j]
        P%=p
        for ix,forms in enumerate((F,W)):
            family={}
            for a,(h,c,s) in enumerate(CASES):
                d=D-s//2
                if (c,s) not in family:
                    val=np.zeros((d+1,b),dtype=np.int64)
                    for j in range(d+1):val[j:]+=forms[c,j]*P[s,:d+1-j]
                    family[c,s]=val%p
                v=(H[h,:d+1]*family[c,s][::-1]).sum(axis=0)%p
                total[ix,a]+=int((v*measure%p).sum())%p
    return total%p*pow(N**rank*(M if surface=='plane' else 1),-1,p)%p

def raw_bound():
    # Replace all fields by independent bosons with 748 components, allow
    # ordered labels and 11 unconstrained momentum variables per slot.
    return sum(748**n*comb(11*n+20,20) for n in range(2,10))

def main(label):
    controls();st=perf_counter();surface=label.removeprefix('st-');stationary=label!=surface
    N,M=(51,1) if surface=='ambient' else (47,19) if surface=='plane' else (47,1)
    # The largest positive coordinate in the complete Weyl numerator is
    # <=20+2*9+9 (B5), or <=20+2*9+7 (B4). Normal weight <=18.
    bound=raw_bound();limit=2*bound;mod=1;v=np.zeros((2,len(CASES)),dtype=object);rec=[]
    for p in primes(N*M):
        t=perf_counter();w=calc(surface,N,M,p,stationary)
        v+=mod*((w.astype(object)-v)*pow(mod,-1,p)%p)
        mod*=p;rec.append([p,perf_counter()-t])
        if mod>limit:break
    for a in range(2):
        for j in range(len(CASES)):
            if 2*v[a,j]>mod:v[a,j]-=mod
            assert abs(v[a,j])<=bound
    for j,(_,c,_) in enumerate(CASES):
        if not c:assert v[0,j]==v[1,j]
    nn,mm=(53,1) if surface=='ambient' else (49,21) if surface=='plane' else (49,1)
    p=next(primes(nn*mm));assert calc(surface,nn,mm,p,stationary).tolist()==(v%p).tolist()
    if surface=='plane' and not stationary:
        before=json.loads((ROOT/'A0012-plane-action-dims.json').read_bytes())['by_histogram']
        for j,(h,c,s) in enumerate(CASES):
            if not c:assert v[0,j]==before[f'{h},{c},{s}']
    if surface=='ambient' and stationary:
        ref=json.loads((ROOT/'A0013-form-ward-counts.json').read_bytes())['rows']
        expected={(h,c,s):a for n,h,c,s,t,a in ref if t=='action'}
        assert all(v[1,j]==expected[fields] for j,fields in enumerate(CASES) if sum(fields)>=3)
    print(json.dumps(dict(surface=surface,stationary=stationary,grid=[N,M],second=[nn,mm,p],certified_bound=str(bound),
        modulus=str(mod),primes_and_seconds=rec,rows=[[h,c,s,*map(int,v[:,j])] for j,(h,c,s) in enumerate(CASES)],
        seconds=perf_counter()-st,columns=['H','C','psi','all stationary C' if stationary else 'formal F','explicit tangential dC jet character']),indent=2))
if __name__=='__main__':main(sys.argv[1])
