"""Exact Spin(9) x Spin(2) dimensions of unmarked ordinary plane actions
through nine fields after conservation and statistics, by complete species
histogram. Use the unreduced off-shell space for dense quantum tomography.
"""
from A0012_spin11_dimensions import primes,primitive,TRACK
from A0012_primary_ghost import counts
from itertools import combinations
from math import prod
from time import perf_counter
import numpy as np
import json,sys
CAP=9;DEG=20
CASES=[(h,c,s) for h in range(CAP+1) for c in range(CAP-h+1) for s in range(0,CAP-h-c+1,2) if h+c+s>=2]
def calc(N,M,p):
    rt,rm=primitive(N,p),primitive(M,p);T=np.array([pow(rt,i,p) for i in range(N)],dtype=np.int64)
    U=np.array([pow(rm,i,p) for i in range(M)],dtype=np.int64)
    grid=np.array([(*v,z) for v in combinations(range(1,(N+1)//2),4) for z in range((M+1)//2)],dtype=np.int16)
    ans=np.zeros(len(CASES),dtype=np.int64);inv2=pow(2,-1,p)
    for offset in range(0,len(grid),1024):
        if any((q/t).exists() for q in (TRACK,TRACK.parent) for t in ('STOP','PAUSE')):raise SystemExit('control file')
        loc=grid[offset:offset+1024].astype(np.int64).T;X,z=loc[:4],loc[4];b=len(z);measure=(1+(z!=0)).astype(np.int64)
        for j,x in enumerate(X):
            for e in [x]+[x+y for y in X[:j]]+[x-y for y in X[:j]]:
                measure=measure*(1-T[e%N])%p*(1-T[(-e)%N])%p
        ex=np.vstack((np.zeros((1,b),dtype=np.int64),X,-X))
        chars={}
        for k in range(1,CAP+1):
            tangent=T[(k*ex)%N];normal=np.vstack((U[(k*z)%M],U[(-k*z)%M]));ev=np.vstack((tangent,normal))
            V=ev.sum(axis=0)%p
            H=(V*V+(ev*ev%p).sum(axis=0))*inv2%p
            a=np.zeros((4,b),dtype=np.int64);a[0]=1
            for x in ev:
                for j in range(3,0,-1):a[j]=(a[j]+x*a[j-1])%p
            sp=np.ones(b,dtype=np.int64)
            for x in X:sp=sp*(T[(k*x*pow(2,-1,N))%N]+T[(-k*x*pow(2,-1,N))%N])%p
            sp=sp*(U[(k*z*pow(2,-1,M))%M]+U[(-k*z*pow(2,-1,M))%M])%p
            hr=np.zeros((DEG//k+1,b),dtype=np.int64);hr[0]=1
            for x in tangent:
                for d in range(1,len(hr)):hr[d]=(hr[d]+x*hr[d-1])%p
            chars[k]=[hr*H%p,hr*a[3]%p,hr*(V*sp%p)%p*(1 if k%2 else -1)]
            if k==1:
                det=np.zeros((10,b),dtype=np.int64);det[0]=1
                for x in tangent:
                    for j in range(9,0,-1):det[j]=(det[j]-x*det[j-1])%p
        blocks=[]
        for typ in range(3):
            Z=np.zeros((CAP+1,DEG+1,b),dtype=np.int64);Z[0,0]=1
            for n in range(1,CAP+1):
                for k in range(1,n+1):
                    for d,tr in enumerate(chars[k][typ]):
                        u=k*d;Z[n,u:]+=tr*Z[n-k,:DEG+1-u]
                Z[n]=Z[n]%p*pow(n,-1,p)%p
            blocks.append(Z)
        H,C,S=blocks;S0=S.copy()
        for j in range(1,10):S[:,j:]+=det[j]*S0[:,:DEG+1-j]
        S%=p
        # For fixed c,s convolve only to the one required action degree, reusing it for all h.
        for s in range(0,CAP+1,2):
            d=DEG-s//2
            for c in range(CAP-s+1):
                v=np.zeros((d+1,b),dtype=np.int64)
                for j in range(d+1):v[j:]+=C[c,j]*S[s,:d+1-j]
                v%=p
                for h in range(CAP-c-s+1):
                    if h+c+s<2:continue
                    vv=(H[h,:d+1]*v[::-1]).sum(axis=0)%p
                    i=CASES.index((h,c,s));ans[i]=(ans[i]+int((vv*measure%p).sum()))%p
    return [int(v)*pow(N**4*M,-1,p)%p for v in ans]
def main():
    # Max absolute tangent exponent <=20+2*9+7=45. Normal exponent <=18.
    N,M=47,19;bound=counts()['ambient_count'];mod=1;res=[0]*len(CASES);rec=[]
    for p in primes(N*M):
        st=perf_counter();v=calc(N,M,p)
        for i,x in enumerate(v):res[i]+=mod*((x-res[i])*pow(mod,-1,p)%p)
        mod*=p;rec.append([p,perf_counter()-st,v])
        (TRACK/'work/A0012-plane-action-progress.json').write_text(json.dumps([mod,rec]),encoding='ascii')
        if mod>2*bound:break
    assert all(z<bound for z in res)
    pp=next(primes(49*23));second=calc(49,23,pp);assert second==[z%pp for z in res]
    print(json.dumps(dict(grid=[N,M],check=[49,23,pp],CRT_modulus=str(mod),by_histogram={','.join(map(str,q)):z for q,z in zip(CASES,res)},
       total=sum(res),receipts=rec,scope='connected Spin(9) x Spin(2), all 11D H,C,psi components, polynomial 9D tangent momenta, IBP and Bose/Fermi symmetry; before fixed-free normalization, equations of motion and discrete parity'),indent=2))
if __name__=='__main__':main()

