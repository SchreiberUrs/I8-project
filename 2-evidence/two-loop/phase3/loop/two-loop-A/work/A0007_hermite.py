"""Recover the complete scalar-normal homogeneous polynomial at sparse physical
three-leg circuits. Modular elimination selects rows; density bounds and an
exact nonsingular integer minor certify interpolation over Q.
"""
from A0007_interval_master import *
from A0006_seven_markings import PTS
from itertools import combinations_with_replacement
from math import gcd
from flint import fmpz_mat

def circ(S):
    h=[0]*7
    for j,k in enumerate(S):
        x,y=PTS[S[(j+1)%3]];u,v=PTS[S[(j+2)%3]]
        h[k]=x*v-y*u
    g=gcd(*h);h=tuple(x//g for x in h)
    assert all(sum(q*r[j] for q,r in zip(h,PTS))==0 for j in (0,1))
    return h

def residual(h):return tuple(h[i]-h[6] for i in range(2,6))
def homogeneous(d,n):return [a for a in multi(d,n) if sum(a)==n]
def entries(u,D,cols):
    delta=tuple(D.count(i) for i in range(4))
    return [prod(fac(e)//fac(e-j)*x**(e-j) for e,j,x in zip(E,delta,u))
            if all(e>=j for e,j in zip(E,delta)) else 0 for E in cols]
def plan(n):
    cols=homogeneous(4,n);N=len(cols);selected=[];mat=[];piv={};ranks=[];prime=1009
    S=list(combinations(range(7),3))
    for j in range(5):
        for s in S:
            u=residual(circ(s))
            for D in combinations_with_replacement(range(4),j):
                a=entries(u,D,cols);z=[v%prime for v in a]
                for k,b in sorted(piv.items()):
                    if z[k]:
                        t=z[k];z=[(v-t*w)%prime for v,w in zip(z,b)]
                if not any(z):continue
                k=next(i for i,v in enumerate(z) if v);mul=pow(z[k],-1,prime)
                piv[k]=[v*mul%prime for v in z]
                selected.append((s,D));mat.append(a)
                if len(piv)==N:break
            if len(piv)==N:break
        ranks.append(len(piv))
        if len(piv)==N:break
    assert len(mat)==N
    M=fmpz_mat(mat);det=int(M.det());assert det and det%prime
    return dict(degree=n,dimension=N,cumulative_ranks=ranks,selected=selected,
                determinant=str(det),max_jet=len(ranks)-1)
if __name__=='__main__':
    controls();print(json.dumps([plan(n) for n in (7,8)],indent=2))

