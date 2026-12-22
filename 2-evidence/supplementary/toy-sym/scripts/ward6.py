"""Exact bosonic Ward extraction; no Born-Infeld coefficients used by solver."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from functools import lru_cache
import json, sys
from pathlib import Path
D=6
G=[[0]*D for _ in range(D)]
for i,j,v in [(0,3,1),(1,2,-1),(4,5,1)]: G[i][j]=G[j][i]=v

def dot(a,b): return sum(a[i]*G[i][j]*b[j] for i in range(D) for j in range(D) if G[i][j])
def add(*xs): return tuple(sum(v) for v in zip(*xs))
def neg(x): return tuple(-v for v in x)
def outer(a,b): return (a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1],0,0)
def wave(p,e): return (p,e)
def trword(ws):
    # F^a_b = p^a e_b - e^a p_b; expand rank-one factors.
    ans=0
    for bits in product((0,1),repeat=len(ws)):
        term=(-1)**sum(bits)
        for i in range(len(ws)):
            j=(i+1)%len(ws)
            term*=dot(ws[i][1-bits[i]],ws[j][bits[j]])
            if not term: break
        ans+=term
    return ans
class Vertex:
    def __init__(self,ws): self.ws=tuple(ws)
    @lru_cache(None)
    def trace(self,ids):
        if len(ids)%2: return 0
        # cyclic invariance fixes first; sum all labelled permutations.
        return len(ids)*sum(trword(tuple(self.ws[i] for i in (ids[0],)+p)) for p in permutations(ids[1:]))
    def monomial(self,parts,ids=None):
        if ids is None: ids=tuple(range(len(self.ws)))
        if not parts: return int(not ids)
        k=parts[0]
        return sum(self.trace(c)*self.monomial(parts[1:],tuple(i for i in ids if i not in c)) for c in combinations(ids,k))
    def quartic(self): return self.monomial((4,))-Q(1,4)*self.monomial((2,2))
    def six(self): return [self.monomial(p) for p in [(6,),(4,2),(2,2,2)]]
def fixture(seed=0):
    # All p are rank-one bispinors. Last two solve momentum conservation.
    ls=[(1,i+1) for i in range(4)]+[(1,0),(0,1)]
    ts=[(1+seed,2),(3,-1-seed),(-2,3+seed),(2+seed,1)]
    ts+=[tuple(-sum(ls[i][0]*ts[i][j] for i in range(4)) for j in range(2)),tuple(-sum(ls[i][1]*ts[i][j] for i in range(4)) for j in range(2))]
    ps=[outer(l,t) for l,t in zip(ls,ts)]
    assert add(*ps)==(0,)*D and all(dot(p,p)==0 for p in ps)
    return ls,ts,ps
def waves(seed,kind):
    ls,ts,ps=fixture(seed)
    # Reference (1,7) avoids the special last spinors.
    es=[outer((1,7),t) for t in ts]
    if kind=='mhv': es[:2]=[outer(l,(2,5)) for l in ls[:2]]
    if kind=='scalar2': es[:2]=[(0,0,0,0,1,0),(0,0,0,0,0,1)]
    if kind=='scalar4': es[:4]=[(0,0,0,0,1,0),(0,0,0,0,1,0),(0,0,0,0,0,1),(0,0,0,0,0,1)]
    assert all(dot(p,e)==0 for p,e in zip(ps,es))
    return [wave(p,e) for p,e in zip(ps,es)]
def current(ws,p):
    return [Vertex(ws+[wave(p,tuple(int(i==j) for i in range(D)))]).quartic() for j in range(D)]
def exchange(ws):
    out=Q(0); cuts=[]
    for ids in combinations(range(6),3):
        if 0 not in ids: continue
        other=tuple(i for i in range(6) if i not in ids)
        p=add(*(ws[i][0] for i in ids)); mass=dot(p,p)
        assert mass
        jl=current([ws[i] for i in ids],neg(p)); jr=current([ws[i] for i in other],p)
        assert sum(jl[i]*p[i] for i in range(D))==0
        assert sum(jr[i]*p[i] for i in range(D))==0
        # G inverse equals G. K for L0=tr(F^2)/4 at opposite momenta is +p^2 G.
        # Eliminating a field gives - J K^{-1} J.
        val=-Q(dot(jl,jr),mass)
        cuts.append((ids,str(mass),str(val))); out+=val
    return out,cuts

def solve(rows):
    a=[[Q(x) for x in r] for r in rows]; piv=[]; k=0
    for c in range(len(a[0])-1):
        ix=next((i for i in range(k,len(a)) if a[i][c]),None)
        if ix is None: continue
        a[k],a[ix]=a[ix],a[k]; v=a[k][c]; a[k]=[x/v for x in a[k]]
        for i in range(len(a)):
            if i!=k:
                v=a[i][c]; a[i]=[x-v*y for x,y in zip(a[i],a[k])]
        piv.append(c); k+=1
    assert all(any(r[:-1]) or not r[-1] for r in a), 'inconsistent extraction (not an obstruction certificate)'
    return piv,a

def main():
    rows=[]; data=[]
    for seed in range(2):
        for kind in ['plus','mhv','scalar2','scalar4']:
            ws=waves(seed,kind); c=Vertex(ws).six(); e,cuts=exchange(ws)
            row=c+[-e]; rows.append(row)
            data.append(dict(seed=seed,kind=kind,contact=list(map(str,c)),exchange=str(e),cuts=cuts))
            print(seed,kind,list(map(str,row)),flush=True)
    piv,rref=solve(rows)
    print('pivots',piv,'rref',rref,flush=True)
    out={'conventions':'L0=trF2/4; L1=trF4-(trF2)^2/4; L2=x trF6+y trF4 trF2+z(trF2)^3','data':data,'pivots':piv,'rref':[[str(x) for x in r] for r in rref]}
    (Path(__file__).resolve().parents[1]/'results/ward6.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__': main()

