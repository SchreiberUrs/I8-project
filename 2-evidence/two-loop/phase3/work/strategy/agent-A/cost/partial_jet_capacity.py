"""Horizontal normal-jet deficit of a partially resolved Schur menu on an ordinary rank locus."""
from collections import defaultdict
from time import perf_counter,process_time
from math import prod
import json
from partial_shape_capacity import (np,grid,dimension_n,transpose,COST,ULTRA,read,check_stop)

def det_character(sh,chars,dual=False):
    n=len(sh);z=len(chars[0]);D={0:np.ones(z,np.int64)}
    for i in range(n):
        E={}
        for mask,x in D.items():
            for j in range(n):
                k=sh[i]-i+j
                if mask>>j&1 or not 0<=k<len(chars):continue
                m=mask|(1<<j);a=(-1)**((mask>>(j+1)).bit_count())*(x*chars[k]%MOD)
                E[m]=(E.get(m,0)+a)%MOD
        D=E
    return D[(1<<n)-1]

def compute(prime,shapes,vs,N=64):
    global MOD
    MOD=prime;p=prime
    e,rho=grid(p,N)
    root=next(pow(i,(p-1)//N,p) for i in range(2,p) if pow(i,(p-1)//2,p)!=1)
    z=np.array([pow(root,i,p) for i in range(N)],np.int64)
    xx=np.repeat(np.arange(N),N);yy=np.tile(np.arange(N),N)
    h=[np.ones(N*N,np.int64)]+[np.zeros(N*N,np.int64) for _ in range(12)]
    for k in [0*xx,2*xx,-2*xx,2*yy,-2*yy]:
        a=z[k%N]
        for j in range(1,len(h)):h[j]=(h[j]+a*h[j-1])%p
    vchar={nu:det_character(nu,h) for nu in vs}
    for nu,y in vchar.items():assert y[0]==dimension_n(nu+(0,)*(5-len(nu)))%p
    inv=pow(N*N,-1,p);out={}
    for s in shapes:
        check_stop();f=det_character(s,e);assert f[0]==dimension_n(transpose(s))%p
        f=f*rho%p
        for nu,y in vchar.items():
            assert sum(s)+2*sum(nu)+6<N
            out[s,nu]=int((f*y%p).sum())*inv%p
    return out

def main():
    st=perf_counter();cpu=process_time();A=read(COST/'partial-shape-capacity.json')['rows']
    h0=read(ULTRA/'three-plane-horizontal.json')['rows'][-1]
    h1=read(ULTRA/'three-plane-jet-fibres.json')['rows'][-1]
    h2=read(ULTRA/'horizontal-label-intervals.json')['rows'][-1]
    assert h0['n']==h1['n']==h2['n']==9
    base={(tuple(nu),tuple(b)):L for nu,b,L,raw,net in h0['nonzero'] if sum(nu)<=7}
    exposed={(tuple(nu),tuple(b)) for nu,b,L,m,ang in h1['rows']}
    hi={(tuple(nu),tuple(b)):U for nu,b,L,U,ints in h2['rows']}
    # If the refined archive did not consider a sector, retain its original
    # unfiltered horizontal ceiling. Missing after the *input* catalogue has
    # been entered means the subsequent upper screens eliminated that label.
    caps={k:(min(v,hi.get(k,0)) if k in exposed else v) for k,v in base.items()}
    assert all(c>=0 for c in caps.values())
    vs=sorted({nu for (nu,b),v in caps.items() if v});sh=[tuple(x['shape']) for x in A]
    p,r=998244353,1004535809
    X=compute(p,sh,vs);Y=compute(r,sh,vs)
    V={k:a+p*((Y[k]-a)*pow(p,-1,r)%r) for k,a in X.items()}
    rows=[]
    for s,old in zip(sh,A):
        d=old['flavor_dimension'];assert V[s,()]==old['spin5_singlets']
        vals=[0]*6;terms=[]
        for nu in vs:
            spin=V[s,nu];assert spin<=d*dimension_n(nu+(0,)*(5-len(nu)))<p*r
            total=sum(mult*caps.get((nu,tuple(b)),0) for b,mult,L in old['labels'])
            if not total:continue
            value=spin*total;vals[len(nu)]+=value
            terms.append([nu,total,spin,value])
        assert vals[0]==old['missed_dimension']
        rows.append(dict(shape=s,w=old['weight'],one_weight_by_normal_rank=vals,terms=terms))
    for s in [(4,3,3,3,3),(4,4,3,3,2),(5,3,3,3,2)]:
        z=next(x for x in rows if x['shape']==s);print(s,z['one_weight_by_normal_rank'],flush=True)
    print('refined sectors',len(exposed),'extra raw nonzeros',sum(v>0 and k not in exposed for k,v in caps.items()),flush=True)
    check_stop();(COST/'partial-jet-capacity.json').write_text(json.dumps(dict(rows=rows,
          arithmetic_primes=[p,r],retained_fallback=sum(v>0 and k not in exposed for k,v in caps.items()),
          cpu_s=process_time()-cpu,elapsed_s=perf_counter()-st),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
