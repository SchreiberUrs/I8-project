"""Exact Lorentz algebra; Poly adapted from this project's abelian toy-sym test."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
D=10
MAP=[(3,1),(2,-1),(1,-1),(0,1),(5,1),(4,1),(7,1),(6,1),(9,1),(8,1)]
def lower(v):return tuple(s*v[j] for j,s in MAP)
def dot(a,b):return sum(x*y for x,y in zip(a,lower(b)))
def add(*vs):return tuple(map(sum,zip(*vs)))
def neg(v):return tuple(-x for x in v)
def outer(a,b):return (a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])+(0,)*6
def fm(p,e):
    pl,el=lower(p),lower(e)
    return tuple(tuple(p[i]*el[j]-e[i]*pl[j] for j in range(D)) for i in range(D))
def mm(a,b):
    cols=list(zip(*b))
    return tuple(tuple(sum(x*y for x,y in zip(row,col) if x and y) for col in cols) for row in a)
class Poly:
    def __init__(self,ws):self.fs=[fm(*w) for w in ws];self.n=len(ws)
    @lru_cache(None)
    def power(self,ids):
        if not ids:return tuple(tuple(int(i==j) for j in range(D)) for i in range(D))
        pieces=[mm(self.power(tuple(j for j in ids if j!=i)),self.fs[i]) for i in ids]
        return tuple(tuple(sum(p[i][j] for p in pieces) for j in range(D)) for i in range(D))
    @lru_cache(None)
    def trace(self,ids):
        if len(ids)%2:return 0
        a=self.power(ids);return sum(a[i][i] for i in range(D))
    @lru_cache(None)
    def mon(self,parts,ids):
        if not parts:return int(not ids)
        return sum(self.trace(c)*self.mon(parts[1:],tuple(i for i in ids if i not in c)) for c in combinations(ids,parts[0]))
    def vertex(self,terms):return sum(c*self.mon(parts,tuple(range(self.n))) for parts,c in terms)
    def current(self,p,terms):
        # Differentiate each trace factor, keeping all other trace factors.
        # k tr(F^(k-1) delta F) replaces the k cyclic positions.
        j=[0]*D; ids=tuple(range(self.n))
        for parts,coef in terms:
            for pos,k in enumerate(parts):
                rest=parts[:pos]+parts[pos+1:]
                for sub in combinations(ids,k-1):
                    weight=coef*k*self.mon(rest,tuple(i for i in ids if i not in sub))
                    if not weight:continue
                    a=self.power(sub)
                    # tr(A(p e_flat - e p_flat))=e_flat A p - p_flat A e.
                    ap=tuple(sum(a[i][j]*p[j] for j in range(D)) for i in range(D))
                    pap=tuple(sum(lower(p)[i]*a[i][j] for i in range(D)) for j in range(D))
                    lap=lower(ap)
                    for jx in range(D):j[jx]+=weight*(lap[jx]-pap[jx])
        assert sum(j[i]*p[i] for i in range(D))==0
        return tuple(j)
V4=[((4,),Q(1)),((2,2),-Q(1,4))]
