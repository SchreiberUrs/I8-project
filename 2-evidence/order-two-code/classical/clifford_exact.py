"""Exact complex Clifford/pure-spinor obstruction probe; no GAMMA required.
Rhat_ab = 6 R_(0,2)ab(s,s), using GSS (162). Finite exact witnesses.
"""
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import json,random
class ZI:
    """Gaussian integers, exact Python arbitrary-precision integer arithmetic."""
    def __init__(self,a=0,b=0):self.a,self.b=(a.a,a.b) if isinstance(a,ZI) else (a,b)
    def __add__(self,z):
        z=ZI(z);return ZI(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __neg__(self):return ZI(-self.a,-self.b)
    def __sub__(self,z):return self+-ZI(z)
    def __rsub__(self,z):return ZI(z)+-self
    def __mul__(self,z):
        z=ZI(z);return ZI(self.a*z.a-self.b*z.b,self.a*z.b+self.b*z.a)
    __rmul__=__mul__
    def __eq__(self,z):z=ZI(z);return self.a==z.a and self.b==z.b
    def __str__(self):return str(self.a) if self.b==0 else f'({self.a}+{self.b}i)'
I=ZI(0,1)
def matmul(a,b):return [[sum((x*y for x,y in zip(row,col)),ZI()) for col in zip(*b)] for row in a]
def trace(a):return sum((a[j][j] for j in range(len(a))),ZI())
D=11;N=32
# Fock basis is labelled by subsets of five generators (binary masks).
# gamma_(2j)=creation+annihilation, gamma_(2j+1)=i(creation-annihilation).
def gamma(j,m):
    if j==10:return m,(-1)**m.bit_count()
    k=j//2; sg=(-1)**(m&((1<<k)-1)).bit_count()
    return m^(1<<k), sg*(1 if j%2==0 else (I if not (m>>k&1) else -I))
def apply(seq,m):
    z=ZI(1)
    for j in reversed(seq):m,t=gamma(j,m);z*=t
    return m,z
def sign(seq):return (-1)**sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])
def make_bilinear(spinor):
    @lru_cache(None)
    def bilinear(seq):
        if len(set(seq))!=len(seq):return ZI(0)
        val=0
        for m,z in spinor.items():
            m,t=apply(seq,m);m,u=apply((1,3,5,7,9),m)
            val+=spinor.get(m,0)*z*t*u
        return ZI(val)
    return bilinear
def rmatrix(flux,bilin):
    out=[[ZI() for b in range(D)] for a in range(D)]
    for a,b in combinations(range(D),2):
        z=0
        for inds,f in flux.items():
            if a in inds and b in inds:
                rem=tuple(x for x in inds if x not in (a,b))
                z+=2*f*sign((a,b)+rem)*bilin(rem)
            elif a not in inds and b not in inds:
                z+=f*bilin((a,b)+inds)
        out[a][b]=ZI(z);out[b][a]=-out[a][b]
    return out
def sample(spinor,flux):
    bi=make_bilinear(spinor)
    vec=[bi((a,)) for a in range(D)]
    r=rmatrix(flux,bi);r2=matmul(r,r);t2=trace(r2);t4=trace(matmul(r2,r2))
    return {'spinor':{str(k):str(v) for k,v in spinor.items()},'pure':all(x==0 for x in vec),
            'vector_bilinear':[str(x) for x in vec],'tr_Rhat2':str(t2),'tr_Rhat4':str(t4),
            'four_times_anomaly':str(4*t4-t2*t2),
            'eight_times_hypothesisH_unshifted_trace_shape':str(8*t4-t2*t2),
            'flux':{','.join(map(str,k)):v for k,v in flux.items()},
            'Rhat':[[str(x) for x in row] for row in r]}
