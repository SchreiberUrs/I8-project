"""Bose-projected flag tableaux, certified by independent evaluations of the full-dimensional flag."""
from functools import cache
from itertools import product,combinations,permutations
from math import prod
from pathlib import Path
import numpy as np,json
from three_dimensional_trace import parity
root=Path(__file__).resolve().parent;P=1009
@cache
def parents(lam,c):
    if sum(lam)==0:return ()
    k=sum(lam)//c
    return tuple(t for t in product(*(range(b,a+1) for a,b in zip(lam,lam[1:]+(0,)))) if sum(t)==sum(lam)-c and sum(x>0 for x in t)<=k-1)
def tableau(lam,c,rng):
    T=[[] for _ in lam]
    for k in reversed(range(6)):
        opts=parents(lam,c);mu=opts[int(rng.integers(len(opts)))]
        for i,(a,b) in enumerate(zip(lam,mu)):T[i]+=[k]*(a-b)
        lam=mu
    for row in T:row.reverse()
    return tuple(tuple(r[i] for r in T if len(r)>i) for i in range(len(T[0])))
minors={k:list(combinations(range(6),k)) for k in (2,3,4)}
perms=list(permutations(range(6)));sg=np.array([parity(p) for p in perms],dtype=np.int8)
maps={};signs={}
for k,terms in minors.items():
    for t in terms:
        x=[tuple(p[j] for j in t) for p in perms]
        maps[t]=np.array([terms.index(tuple(sorted(v))) for v in x],dtype=np.int16)
        signs[t]=np.array([parity(v) for v in x],dtype=np.int8)
def sym_table(t,n):
    phase=sg.copy() if n//4%2 else np.ones(720,dtype=np.int8)
    for v in t:phase*=signs[v]
    return phase
def val(t,n,ws):
    z=sym_table(t,n)[None,:].astype(np.int64)
    for w in t:z=z*ws[len(w)][:,maps[w]]%P
    return z.sum(axis=1)%P

def det4(m):
    ans=0
    for p in permutations(range(len(m))):ans+=parity(p)*prod(int(m[i,j]) for i,j in enumerate(p))
    return ans%P
def uniforms(N,rng):
    # A generic 4-by-6 matrix gives a flag by successive row spans.
    tabs={k:[] for k in minors}
    for _ in range(N):
        Z=rng.integers(0,P,(4,6))
        for k,ts in minors.items():tabs[k].append([det4(Z[:k,t]) for t in ts])
    return {k:np.array(x,dtype=np.int64) for k,x in tabs.items()}
def basis(rec,ws,rng):
    a,b,n=rec['a'],rec['b'],rec['n']
    cols=[];pivs={};tested=0;seen=set()
    while len(cols)<rec['contacts_per_copy'] and tested<10000:
        T=tableau(tuple(rec['partition']),4+n//4,rng)
        if T in seen:continue
        seen.add(T);tested+=1
        v=val(T,n,ws)
        for j,u in pivs.items():v=(v-v[j]*u)%P
        nz=np.flatnonzero(v)
        if not len(nz):continue
        j=int(nz[0]);pivs[j]=v*pow(int(v[j]),-1,P)%P;cols.append(T)
    assert len(cols)==rec['contacts_per_copy'],(a,b,tested,len(cols))
    print('flag basis',a,b,len(cols),'tableaux tested',tested,flush=True)
    return dict(n=n,a=a,b=b,tableaux=cols,geometric_multiplicity=rec['geometric_multiplicity'])
if __name__=='__main__':
    rng=np.random.default_rng(418);ws=uniforms(32,rng)
    recs=json.loads((root/'spin7-flag-contacts.json').read_text())
    data=[basis(r,ws,rng) for r in recs]
    (root/'geometric-flag-basis.json').write_text(json.dumps(data,separators=(',',':')))
