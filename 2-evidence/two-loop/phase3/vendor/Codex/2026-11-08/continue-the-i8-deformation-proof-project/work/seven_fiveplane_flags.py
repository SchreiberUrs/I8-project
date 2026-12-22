"""Bott--Koszul contact bounds at seven particles on a fixed five-plane."""
from functools import cache
from math import factorial
import sys,json
import numpy as np
import five_character_fast as F
B=F.B;root=B.root
def bott(lam):
    n=len(lam);rho=tuple(range(n,0,-1));y=tuple(a+b for a,b in zip(lam,rho))
    if 0 in y or len(set(map(abs,y)))!=n:return None
    j=sum(x<0 for x in y)+sum((a<b)+(a+b<0) for i,a in enumerate(y) for b in y[i+1:])
    return j,tuple(a-b for a,b in zip(sorted(map(abs,y),reverse=True),rho))
def run(w,all_types=False,alt=False):
    from itertools import combinations_with_replacement
    nus=([t[::-1] for t in combinations_with_replacement(range(5),3)] if all_types else
         sorted({(0,0,0),(4,0,0),*((i,i,0) for i in range(5)),*((4,i,i) for i in range(5))}))
    rows=[];fil=[]
    for nu in nus:
        for q in range(-3,(w-8)//2+1):
            # Relative Bott on the isotropic two-plane inside the ten-dimensional symplectic quotient.
            tail=bott((q,q)+nu)
            if not tail:continue
            j,t=tail;kdata=[]
            for k in range(7):
                a=w-8-k-q
                expected=bott((a,a,q,q)+nu) if a>=q else None
                h=bott((a,a)+t)
                kdata.append((k,h))
                if expected:rows.append((nu,q,k,expected[0],expected[1]))
            fil.append(dict(nu=nu,q=q,d=j,tail=t,terms=kdata))
    maxn=max([sum(lam) for _,_,k,j,lam in rows if j<=k+1]+[0])
    N=2*((maxn+1)//2)
    F.N=N;F.parts=[t for i in range(0,N+1,2) for t in B.types(i)]
    F.index={t:i for i,t in enumerate(F.parts)};F.degrees=np.array(list(map(sum,F.parts)))
    F.leg.cache_clear();F.cycle.cache_clear();F.blocks=F.make_splits()
    cs=list(B.types(7));vals=np.array([F.cycle(c) for c in cs],dtype=object)
    @cache
    def dim(lam,k):
        n=sum(lam)
        if n%2:return 0
        idx=np.flatnonzero(F.degrees==n);den=factorial(n)
        ch=np.array([B.sym_char(lam,F.parts[i])*(den//B.z(F.parts[i])) for i in idx],dtype=object)
        tmp=vals[:,idx]@ch;assert all(x%den==0 for x in tmp)
        u=sum(5040//B.z(c)*int(x//den)*B.ext_std(c,k)*(-1)**((7-len(c))*alt) for c,x in zip(cs,tmp))
        assert u%5040==0 and u>=0
        return u//5040
    small=[dict(nu=nu,q=q,k=k,j=j,sp14=l,dim=dim(tuple(x for x in l if x),k)) for nu,q,k,j,l in rows if j<=k+1]
    for nu in nus:
        eq=[(z['k'],z['q'],z['dim']) for z in small if z['nu']==nu and z['j']==z['k'] and z['dim']]
        e=sum((-1)**z['k']*z['dim'] for z in small if z['nu']==nu and z['j']==0)
        if eq or not all_types:print(w,nu,'equal',eq,'ordinary Euler',e,flush=True)
    suf=('-all-alt' if alt else '-all') if all_types else ''
    (root/f'seven-fiveplane-koszul-{w}{suf}.json').write_text(json.dumps(dict(w=w,terms=small,filtration=fil)))
if __name__=='__main__':
    if sys.argv[1] in ('all','alt'):
        for w in sys.argv[2:]:run(int(w),True,sys.argv[1]=='alt')
    else:
        for w in sys.argv[1:]:run(int(w))
