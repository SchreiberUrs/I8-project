"""Free singleton observation dimensions by field histogram. Primary-ghost
rows are unconserved stationary jets; nine-physical rigid rows are conserved
physical Ward jets. Exact Weyl/CRT, including an independent grid check.
"""
from A0012_spin11_dimensions import primes,primitive,TRACK
from A0012_primary_ghost import counts
from A0012_ordinary_species import comps
from itertools import combinations
from time import perf_counter
import numpy as np
import json
D=21
cases=[(n,h,c,s,g) for n in range(1,10) for h,c,s in comps(n) for g in (['spin'] if s%2 else ['vector','form']) if n<9 or g=='spin']
def powers(chars,kmax,delta):
    b=chars[1].shape[1];Z=np.zeros((kmax+1,D+1,b),dtype=np.int64);Z[0,0]=1
    for n in range(1,kmax+1):
        for k in range(1,n+1):
            for j,u in enumerate(chars[k]):
                d=k*j
                if d>D:break
                Z[n,d:]+=u*Z[n-k,:D+1-d]
        Z[n]=Z[n]%delta*pow(n,-1,delta)%delta
    return Z
def calc(N,p,actions=False):
    catalog=action_cases if actions else cases
    rt=primitive(N,p);T=np.array([pow(rt,i,p) for i in range(N)],dtype=np.int64)
    grid=np.array(list(combinations(range(1,(N+1)//2),5)),dtype=np.int16);ans=np.zeros(len(catalog),dtype=np.int64);iv=pow(2,-1,p)
    for start in range(0,len(grid),1024):
        if any((q/t).exists() for q in (TRACK,TRACK.parent) for t in ('STOP','PAUSE')):raise SystemExit('control file')
        X=grid[start:start+1024].astype(np.int64).T;b=X.shape[1];measure=np.ones(b,dtype=np.int64)
        for j,x in enumerate(X):
            for e in [x]+[x+y for y in X[:j]]+[x-y for y in X[:j]]:measure=measure*(1-T[e%N])%p*(1-T[-e%N])%p
        ex=np.vstack((np.zeros((1,b),dtype=np.int64),X,-X))
        mm=[{} for _ in range(3)];ww=[{} for _ in range(3)]
        for k in range(1,10):
            ev=T[(k*ex)%N];V=ev.sum(axis=0)%p;S=np.ones(b,dtype=np.int64)
            for x in X:S=S*(T[(k*x*ivN(N))%N]+T[(-k*x*ivN(N))%N])%p
            lam=np.zeros((12,b),dtype=np.int64);lam[0]=1;hr=np.zeros((D//k+4,b),dtype=np.int64);hr[0]=1
            for x in ev:
                for j in range(11,0,-1):lam[j]=(lam[j]+x*lam[j-1])%p
                for j in range(1,len(hr)):hr[j]=(hr[j]+x*hr[j-1])%p
            B=((V**2-lam[2])%p,lam[3],V*S%p);sg=1 if k%2 else -1
            Z=tuple(np.zeros((D//k+1,b),dtype=np.int64) for _ in range(3))
            W=tuple(np.zeros_like(a) for a in Z)
            for j in range(D//k+1):
                def r(i):return hr[i] if i>=0 else 0
                Z[0][j]=((r(j)-r(j-2))*B[0]+r(j-3)*V)%p
                Z[1][j]=((r(j)-r(j-2))*B[1]+r(j-3)*lam[2]-r(j-4)*V+r(j-5))%p
                Z[2][j]=sg*((r(j)-r(j-1))*B[2]+r(j-2)*S)%p
                W[0][j]=(Z[0][j]-r(j+1)*V+(lam[2] if j==0 else 0))%p
                W[1][j]=(Z[1][j]-r(j+1)*lam[2]+r(j+2)*V-r(j+3))%p
                W[2][j]=(Z[2][j]-sg*r(j+1)*S)%p
            for i in range(3):mm[i][k]=Z[i];ww[i][k]=W[i]
            if k==1:ghost={'spin':S,'vector':V,'form':lam[2]};det=lam
        groups=((False,mm,9),) if actions else ((False,mm,8),(True,ww,9))
        for phy,collection,nmax in groups:
            H,C,S=(powers(ch,nmax,p) for ch in collection)
            if phy or actions:
                before=S.copy()
                for i in range(1,12):S[:,i:]+=(-1)**i*det[i]*before[:,:D+1-i]
                S%=p
            for s in range(int(phy),nmax+1,2 if phy or actions else 1):
                d=20-s//2 if actions else (41-s)//2 if s%2 else (42-s)//2
                for c in range(nmax-s+1):
                    pol=np.zeros((d+1,b),dtype=np.int64)
                    for j in range(d+1):pol[j:]+=C[c,j]*S[s,:d+1-j]
                    pol%=p
                    for h in ([nmax-c-s] if phy else range(nmax-c-s+1)):
                        n=h+c+s
                        if n<(3 if actions else 1):continue
                        q=(H[h,:d+1]*pol[::-1]).sum(axis=0)%p
                        if actions:
                            i=catalog.index((n,h,c,s));ans[i]=(ans[i]+int((q*measure%p).sum()))%p
                        else:
                            for g in (['spin'] if s%2 else ['vector','form']):
                                i=catalog.index((n,h,c,s,g));ans[i]=(ans[i]+int((q*ghost[g]%p*measure%p).sum()))%p
    return [int(z)*pow(N**5,-1,p)%p for z in ans]
action_cases=[(n,h,c,s) for n in range(3,10) for h,c,s in comps(n) if s%2==0]
def ivN(N):return (N+1)//2
def main():
    read=lambda s:json.loads((TRACK/('work/A0012-'+s+'.json')).read_bytes());a=read('stationary-spin11');w=read('physical-spin11')
    bound=counts()['total_lower']+counts()['ambient_count'];r=[0]*len(cases);mod=1;rec=[]
    for p in primes(51):
        t=perf_counter();v=calc(51,p);rec.append([p,perf_counter()-t,v])
        for i,x in enumerate(v):r[i]+=mod*((x-r[i])*pow(mod,-1,p)%p)
        mod*=p
        if mod>2*bound:break
    assert all(x<bound for x in r)
    p=next(primes(51*53));assert calc(53,p)==[x%p for x in r]
    for n in range(1,10):
        vals=[v for v,k in zip(r,cases) if k[0]==n]
        target=a['primary_susy_by_fields'][n]+a['vector_form_by_fields'][n] if n<9 else w['rigid_spin_Ward_by_ordinary_fields'][9]
        assert sum(vals)==target,(n,sum(vals),target)
    print(json.dumps(dict(rows=[[*k,v] for k,v in zip(cases,r)],CRT=str(mod),second_grid=[53,p],receipts=rec,total=sum(r)),indent=2))
if __name__=='__main__':main()
