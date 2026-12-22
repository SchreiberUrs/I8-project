"""Conserved Spin(11) ranks seen on generic physical products at arities five through ten."""
from itertools import combinations
from math import comb
from pathlib import Path
from time import process_time
import argparse
import json
import numpy as np
from B15_portfolio_ranks import DEG, RIGID, primes_for, root_of_unity, stats

ROOT=Path(__file__).resolve().parent
CASES=[hist for hist in RIGID if sum(hist)>=5]


def one(n,p):
    t=process_time();root=root_of_unity(n,p);T=np.asarray([pow(root,i,p) for i in range(n)],dtype=np.int64)
    grid=list(combinations(range(1,(n+1)//2),5))
    total=np.zeros(len(CASES),dtype=np.int64);controls=np.zeros(4,dtype=np.int64)
    for offset in range(0,len(grid),768):
        if any((d/k).is_file() for d in (ROOT.parent,ROOT.parents[1]) for k in ('STOP','PAUSE')):raise RuntimeError('control')
        x=np.asarray(grid[offset:offset+768],dtype=np.int64).T;b=x.shape[1]
        weight=np.ones(b,dtype=np.int64)
        for i,a in enumerate(x):
            for y in [a]+[a+v for v in x[:i]]+[a-v for v in x[:i]]:
                weight=weight*(1-T[y%n])%p*(1-T[-y%n])%p
        exp=np.vstack((np.zeros((1,b),dtype=np.int64),x,-x));letters=[{} for _ in range(3)]
        for k in range(1,11):
            cap=DEG//k;ev=T[k*exp%n];V=ev.sum(axis=0)%p
            L=np.zeros((12,b),dtype=np.int64);L[0]=1
            h=np.zeros((cap+4,b),dtype=np.int64);h[0]=1
            for a in ev:
                L[1:]=(L[1:]+a*L[:-1])%p
                for j in range(1,cap+4):h[j]=(h[j]+a*h[j-1])%p
            S=np.ones(b,dtype=np.int64)
            for a in x:
                i=k*a*pow(2,-1,n)%n;S=S*(T[i]+T[-i%n])%p
            J=V*S%p;H=(V*V-L[2])%p;C=L[3];h0=h[:cap+1]
            def down(j):
                v=np.zeros_like(h0)
                if j<=cap:v[j:]=h[:cap+1-j]
                return v
            h1,h2,h3,h4,h5=[down(j) for j in range(1,6)]
            mh=((h0-h2)*H+h3*V-h[1:cap+2]*V)%p;mh[0]=(mh[0]+L[2])%p
            mc=((h0-h2)*C-h[1:cap+2]*L[2]+h[2:cap+3]*V-h[3:cap+4]+h3*L[2]-h4*V+h5)%p
            ms=((h0-h1)*J+h2*S-h[1:cap+2]*S)%p
            assert not (mh[0].any() or mh[1].any() or mc[0].any() or ms[0].any())
            for target,w in zip(letters,(mh,mc,(-1 if k%2==0 else 1)*ms)):target[k]=w
            if k==1:
                conserved=L
                for j,a in enumerate((np.ones(b,dtype=np.int64),mh[2],mc[1],ms[1])):
                    controls[j]+=int((a*a%p*weight%p).sum())%p
        H,C,F=[stats(z,b,p) for z in letters]
        fs=F.copy()
        for j in range(1,12):fs[:,j:]+=(-1)**j*conserved[j]*F[:,:DEG+1-j]
        fs%=p;groups={}
        for i,(h,c,f) in enumerate(CASES):
            d=20-f//2
            if (c,f) not in groups:
                v=np.zeros((d+1,b),dtype=np.int64)
                for j in range(d+1):v[j:]+=C[c,j]*fs[f,:d+1-j]
                groups[c,f]=v%p
            v=(H[h,:d+1]*groups[c,f][::-1]).sum(axis=0)%p
            total[i]+=int((v*weight%p).sum())%p
    inv=pow(n**5,-1,p)
    assert (controls%p*inv%p).tolist()==[1,1,1,1]
    return (total%p*inv%p).tolist(),round(process_time()-t,4)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--verify',action='store_true');a=parser.parse_args()
    bound=352**10*comb(110+20-1,20);mod=1;v=np.full(len(CASES),0,dtype=object);rec=[]
    for p in primes_for(31):
        u,time=one(31,p);v+=mod*((np.asarray(u,dtype=object)-v)*pow(mod,-1,p)%p)
        mod*=p;rec.append([31,p,time])
        if mod>2*bound:break
    assert mod>2*bound and all(0<=x<=bound for x in v)
    p=next(primes_for(33));u,time=one(33,p);assert (v%p).tolist()==u;rec.append([33,p,time])
    rows=[[*hist,int(x)] for hist,x in zip(CASES,v)]
    a13=json.loads((ROOT.parents[1]/'two-loop-A'/'work'/'A0013-ward-blocks.json').read_bytes())
    old={tuple(r[:3]):r[-1] for r in a13['rows']}
    assert all(r[-1]==old[tuple(r[:3])] for r in rows if sum(r[:3])<=9)
    result={'by_histogram':rows,'minimum_by_arity':{str(n):min((r[-1],r[:3]) for r in rows if sum(r[:3])==n) for n in range(5,11)},
            'exact_CRT_product':str(mod),'upper_bound':str(bound),'maximum_coordinate_exponent':29,
            'grids':[31,33],'prime_receipts':rec,'control_multiplicities':[1,1,1,1]}
    path=ROOT/'B15-physical-products.json'
    if a.verify:
        old=json.loads(path.read_bytes());assert {k:v for k,v in old.items() if k!='prime_receipts'}==json.loads(json.dumps({k:v for k,v in result.items() if k!='prime_receipts'}))
    else:path.write_bytes((json.dumps(result,sort_keys=True,indent=2)+'\n').encode())
    print(result['minimum_by_arity'],flush=True)


if __name__=='__main__':main()

