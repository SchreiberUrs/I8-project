"""Exact lower-design dimensions after the abelian C gauge Ward identity.
Carry M_h, W_C, M_psi at independent slots. Evaluate the conserved partial
action character as well. Clock readings refer only to this Weyl calculation.
"""
import json
from itertools import combinations
from math import prod
from pathlib import Path
from time import perf_counter
import physical_gravitino_cut
import numpy as np
from A0012_lower_chart_dimensions import powers, primes, primitive, comps
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
D=21
FIELDS=('H','C','S')
loc=[(n,h,c,s,'spin' if s%2 else 'vector') for n in range(1,9) for h,c,s in comps(n)]
act=[(n,h,c,s,'action') for n in range(3,10) for h,c,s in comps(n) if s%2==0]
cases=loc+act

def calculate(grid,prime):
    omega=primitive(grid,prime)
    roots=np.array([pow(omega,i,prime) for i in range(grid)],dtype=np.int64)
    torus=np.array(list(combinations(range(1,(grid+1)//2),5)),dtype=np.int16)
    result=np.zeros(len(cases),dtype=np.int64)
    for offset in range(0,len(torus),1024):
        controls()
        X=torus[offset:offset+1024].astype(np.int64).T
        count=X.shape[1]
        measure=np.ones(count,dtype=np.int64)
        for i,x in enumerate(X):
            for alpha in [x]+[x+y for y in X[:i]]+[x-y for y in X[:i]]:
                measure=measure*(1-roots[alpha%grid])%prime*(1-roots[-alpha%grid])%prime
        weight=np.vstack((np.zeros((1,count),dtype=np.int64),X,-X))
        raw={name:{} for name in FIELDS}
        for k in range(1,10):
            ev=roots[k*weight%grid]
            V=ev.sum(axis=0)%prime
            S=np.ones(count,dtype=np.int64)
            for x in X:
                e=k*x*((grid+1)//2)
                S=S*(roots[e%grid]+roots[-e%grid])%prime
            ext=np.zeros((12,count),dtype=np.int64);ext[0]=1
            sym=np.zeros((D//k+4,count),dtype=np.int64);sym[0]=1
            for x in ev:
                for j in range(11,0,-1):
                    ext[j]=(ext[j]+x*ext[j-1])%prime
                for j in range(1,len(sym)):
                    sym[j]=(sym[j]+x*sym[j-1])%prime
            base={'H':(V*V-ext[2])%prime,'C':ext[3],'S':V*S%prime}
            for name in FIELDS:
                layers=np.zeros((D//k+1,count),dtype=np.int64)
                for j in range(len(layers)):
                    def h(i):return sym[i] if i>=0 else 0
                    if name=='H':
                        jet=(h(j)-h(j-2))*base[name]+h(j-3)*V
                    elif name=='C':
                        stationary=(h(j)-h(j-2))*base[name]+h(j-3)*ext[2]-h(j-4)*V+h(j-5)
                        image=h(j+1)*ext[2]-h(j+2)*V+h(j+3)
                        jet=stationary-image
                    else:
                        jet=(1 if k%2 else -1)*((h(j)-h(j-1))*base[name]+h(j-2)*S)
                    layers[j]=jet%prime
                raw[name][k]=layers
            if k==1:
                determinant=ext;ghost={'spin':S,'vector':V}
        H,C,psi=[powers(raw[name],9,prime) for name in FIELDS]
        actionpsi=psi.copy()
        for j in range(1,12):
            actionpsi[:,j:]+=(-1)**j*determinant[j]*psi[:,:D+1-j]
        actionpsi%=prime
        cache={}
        for idx,(n,h,c,s,g) in enumerate(cases):
            action=g=='action'
            d=20-s//2 if action else (41-s)//2 if s%2 else (42-s)//2
            key=(c,s,d,action)
            if key not in cache:
                z=np.zeros((d+1,count),dtype=np.int64)
                spin=actionpsi if action else psi
                for j in range(d+1):
                    z[j:]+=C[c,j]*spin[s,:d+1-j]
                cache[key]=z%prime
            body=(H[h,:d+1]*cache[key][::-1]).sum(axis=0)%prime
            if not action:body=body*ghost[g]%prime
            result[idx]=(result[idx]+int((body*measure%prime).sum()))%prime
    return [int(x)*pow(grid**5,-1,prime)%prime for x in result]

def main():
    start=perf_counter()
    original=json.loads((ROOT/'A0012-lower-chart-dimensions.json').read_bytes())
    # Raw jet bound used for the full modules also bounds these subquotients
    # before any conservation quotient.
    from A0012_primary_ghost import counts
    bound=counts()['ambient_count']+counts()['total_lower']
    product=1; values=[0]*len(cases);receipts=[]
    for p in primes(51):
        t=perf_counter();v=calculate(51,p);receipts.append([p,perf_counter()-t,v])
        for i,a in enumerate(v):
            values[i]+=product*((a-values[i])*pow(product,-1,p)%p)
        product*=p
        if product>2*bound:break
    pp=next(primes(51*53))
    check=calculate(53,pp)
    assert check==[v%pp for v in values] and max(values)<=bound
    local={tuple(row[:-1]):row[-1] for row in original['rows']}
    ambient=json.loads((ROOT/'A0012-ambient-action-blocks.json').read_bytes())['by_histogram']
    for (n,h,c,s,g),v in zip(cases,values):
        full=ambient[f'{h},{c},{s}'] if g=='action' else local[n,h,c,s,g]
        assert v<=full and (c or v==full)
    rigid=sum(v for (n,h,c,s,g),v in local.items() if n==9)
    print(json.dumps(dict(rows=[[*row,v] for row,v in zip(cases,values)],rigid=rigid,
        surviving_design=sum(values[:len(loc)])+rigid,
        partial_action_by_n={n:sum(v for row,v in zip(cases,values) if row[0]==n and row[-1]=='action') for n in range(3,10)},
        old_design=sum(local.values()),CRT=str(product),bound=str(bound),check_prime=pp,receipts=receipts,
        seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()
