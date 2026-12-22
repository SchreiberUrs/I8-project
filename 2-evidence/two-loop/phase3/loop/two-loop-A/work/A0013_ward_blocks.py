"""Conserved full Ward action dimensions by individual field histogram.
Use the irreducible B5 Weyl characters, independent of the A12 free resolution.
"""
from pathlib import Path
from time import perf_counter
import json
from A0013_ward_independent import field_tables,grid,N,relabel,primes,controls,np
from A0013_pole_dimensions import CASES,stats,raw_bound,D,CAP
ROOT=Path(__file__).resolve().parent
CASES2=[x for x in CASES if sum(x)>=4]

def one_prime(p):
    field,measure,det,_=field_tables(p,physical=True)
    accum=np.zeros(len(CASES2),dtype=np.int64)
    for offset in range(0,len(grid),1024):
        controls();q=slice(offset,offset+1024);b=len(grid[q]);raw=[{} for _ in range(3)]
        for k in range(1,CAP+1):
            I=relabel[k][q]
            for i in range(3):
                raw[i][k]=field[i,:D//k+1][:,I]*((-1)**(k+1) if i==2 else 1)%p
        H,C,S=[stats(ch,p) for ch in raw]
        S0=S.copy()
        for j in range(1,12):S0[:,j:]+=(-1)**j*det[j,q]*S[:,:D+1-j]
        S0%=p;families={}
        for i,(h,c,s) in enumerate(CASES2):
            d=D-s//2
            if (c,s) not in families:
                v=np.zeros((d+1,b),dtype=np.int64)
                for j in range(d+1):v[j:]+=C[c,j]*S0[s,:d+1-j]
                families[c,s]=v%p
            val=(H[h,:d+1]*families[c,s][::-1]).sum(axis=0)%p
            accum[i]+=int((val*measure[q]%p).sum())%p
    return accum%p*pow(N**5,-1,p)%p

def main():
    controls();t=perf_counter();expected=json.loads((ROOT/'A0012-physical-spin11.json').read_bytes())['physical_Ward_action_by_valence']
    mixed=json.loads((ROOT/'A0013-form-ward-counts.json').read_bytes())['rows']
    ref={(h,c,s):v for n,h,c,s,t,v in mixed if t=='action'}
    bound=raw_bound();mod=1;v=np.zeros(len(CASES2),dtype=object);rec=[]
    for p in primes(N):
        start=perf_counter();data=one_prime(p)
        for n in range(4,10):assert sum(a for x,a in zip(CASES2,data) if sum(x)==n)%p==expected[n]%p
        v+=mod*((data.astype(object)-v)*pow(mod,-1,p)%p);mod*=p
        rec.append([p,perf_counter()-start])
        if mod>2*bound:break
    assert max(v)<bound
    for x,a in zip(CASES2,v):
        assert 0<=a<=ref[x] and (x[0] or x[2] or a==ref[x])
    print(json.dumps(dict(grid=N,certified_absolute_bound=str(bound),modulus=str(mod),rows=[[*x,int(a)] for x,a in zip(CASES2,v)],
        independent_A12_valence_totals=expected[4:10],primes_and_seconds=rec,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
