"""Weyl average of the complete reduced Spin(11) jet spaces at weight twenty.
Conserved stationary jet characters and total-momentum Koszul quotient at valence >=3.
"""
from A0012_nine_plane import TRACK
from A0012_primary_ghost import counts
from flint import fmpz
import numpy as np
from itertools import combinations
from math import prod
from time import perf_counter
import json,sys
E=42
def primes(N):
    for m in range(10000//N,1000000//N):
        p=m*N+1
        if p>1000 and fmpz(p).is_prime():yield p
def primitive(N,p):
    div=[i for i in range(2,N+1) if N%i==0 and fmpz(i).is_prime()]
    for a in range(2,p):
        z=pow(a,(p-1)//N,p)
        if z!=1 and all(pow(z,N//r,p)!=1 for r in div):return z
    raise ArithmeticError
def calc(N,p):
    root=primitive(N,p);R=np.array([pow(root,j,p) for j in range(N)],dtype=np.int64)
    arr=np.array(list(combinations(range(1,(N+1)//2),5)),dtype=np.int16)
    out=np.zeros((4,11),dtype=np.int64)
    for start in range(0,len(arr),2048):
        if any((d/v).exists() for d in (TRACK,TRACK.parent) for v in ('STOP','PAUSE')):raise SystemExit('control file')
        X=arr[start:start+2048].astype(np.int64).T;size=X.shape[1]
        measure=np.ones(size,dtype=np.int64)
        for i,x in enumerate(X):
            for e in [x]+[x+y for y in X[:i]]+[x-y for y in X[:i]]:
                measure=measure*(1-R[e%N])%p*(1-R[(-e)%N])%p
        exp=np.vstack((np.zeros((1,size),dtype=np.int64),X,-X))
        char={};inv2=pow(2,-1,p)
        for k in range(1,11):
            ev=R[(k*exp)%N];V=ev.sum(axis=0)%p
            spin=np.prod((R[(k*X*pow(2,-1,N))%N]+R[(-k*X*pow(2,-1,N))%N])[:2],axis=0)%p
            for x in X[2:]:spin=spin*(R[(k*x*pow(2,-1,N))%N]+R[(-k*x*pow(2,-1,N))%N])%p
            lam=np.zeros((12,size),dtype=np.int64);lam[0]=1
            hr=np.zeros((E//(2*k)+1,size),dtype=np.int64);hr[0]=1
            for a in ev:
                for j in range(11,0,-1):lam[j]=(lam[j]+a*lam[j-1])%p
                for j in range(1,len(hr)):hr[j]=(hr[j]+a*hr[j-1])%p
            bos=(V*V-lam[2]+lam[3])%p
            ferm=V*spin%p
            tr=np.zeros((E//k+1,size),dtype=np.int64)
            for b in range(len(tr)):
                j=b//2
                def coeff(shift):return hr[j-shift] if j>=shift else 0
                if b%2:
                    ch=(coeff(0)-coeff(1))*ferm+coeff(2)*spin
                    tr[b]=(-1 if k%2==0 else 1)*ch%p
                else:
                    tr[b]=((coeff(0)-coeff(2))*bos+coeff(3)*(V+lam[2])-coeff(4)*V+coeff(5))%p
            char[k]=tr
            if k==1:det=lam;H=hr;B=bos;S=spin;VS=ferm;VC=(V+lam[2])%p
        Z=np.zeros((11,E+1,size),dtype=np.int64);Z[0,0]=1
        for n in range(1,11):
            for k in range(1,n+1):
                for b,T in enumerate(char[k]):
                    z=k*b;Z[n,z:]+=T*Z[n-k,:E+1-z]
            Z[n]=Z[n]%p*pow(n,-1,p)%p
        def avg(x):return int((x%p*measure%p).sum())%p
        for n in range(11):
            if n:
                bos=sum(((-1)**j)*det[j]*Z[n,40-2*j] for j in range(12))
                out[0,n]=(out[0,n]+avg(bos))%p
            if n<=9:
                out[1,n]=(out[1,n]+avg(S*Z[n,41]))%p
                out[2,n]=(out[2,n]+avg(VC*Z[n,42]))%p
    out=out*pow(N**5,-1,p)%p
    assert out[0,1]==0
    return out
def main():
    N=51;nlist=primes(N);bound=counts()['ambient_count']+counts()['total_lower'];mod=1;res=[0]*44;rec=[]
    while mod<2*bound:
        p=next(nlist);st=perf_counter();out=calc(N,p);v=out.ravel().tolist()
        for j,t in enumerate(v):res[j]+=mod*((t-res[j])*pow(mod,-1,p)%p)
        mod*=p;rec.append([p,perf_counter()-st,v])
        (TRACK/'work/A0012-stationary-spin11-progress.json').write_text(json.dumps(rec),encoding='ascii')
    res[2]=0
    assert all(t<bound for t in res);rows=[res[i:i+11] for i in range(0,44,11)]
    # Cross-grid control at a shared split prime; the second grid has a different set of regular classes.
    pp=next(primes(51*53));check=calc(53,pp);assert all(i==2 or x==res[i]%pp for i,x in enumerate(check.ravel().tolist()))
    # Two null legs of equal and opposite momentum have excess intersection.
    # Use the full off-shell bound there; no accidental Koszul Euler value is used.
    off=json.loads((TRACK/'work/A0012-spin11-dimensions.json').read_bytes())
    rows[0][2]=off['action_by_valence'][2]
    print(json.dumps(dict(grid=N,action_stationary_ceiling_by_valence=rows[0],primary_susy_by_fields=rows[1],
       vector_form_by_fields=rows[2],total_stationary_lower_ceiling=sum(rows[1])+sum(rows[2]),
       action_ceiling=sum(rows[0]),action_ceiling_through_nine=sum(rows[0][:10]),second_grid=[53,pp],
       CRT_modulus=str(mod),bound=str(bound),receipts=rec),indent=2))
if __name__=='__main__':main()
