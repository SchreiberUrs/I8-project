"""Exact one-leg conversion of the one-normal detector to four five-
dimensional Fock species. The archive's real Spin(7) octonion convention
is calibrated by its four- and five-wave physical transformation. Store
Gaussian numerators as pairs of integers with explicit powers of sqrt(2).
"""
from itertools import product
from fractions import Fraction as F
from collections import Counter
from math import prod
import numpy as np,json
from A0010_sew import M
from A0010_fiveplane import matrices
from A0010_trace import side
def tensor(occ):
    # The external tester X is evaluated through X J L^T throughout.
    # Convert its indices to direct spinor-column indices before the local
    # little-Fourier map. The local Hodge complement signs are in comb().
    sgn=1;den=0;states=[(0,0,1)]
    for n,((i,j,s),m0) in enumerate(zip(M.U.pairs,occ)):
        if m0==2:sgn=-sgn
        m=(0,2,1,3)[m0]
        if n*m.bit_count()%2:sgn=-sgn
        if m==0:opts=[(1<<i,0,1),(1<<j,1,s)];den+=1
        elif m==1:opts=[((1<<i)|(1<<j),1,s)]
        elif m==2:opts=[(0,0,1)]
        else:opts=[(1<<i,0,1),(1<<j,1,-s)];den+=1
        states=[(k|h,(p+q)%4,v*w*side(k,h)) for k,p,v in states for h,q,w in opts]
    return den,[(k,p,sgn*v) for k,p,v in states]
def occdeg(m):return (1,0,2,1)[m]
def layer(n):
    cases=[x for x in product(range(4),repeat=4) if sum(map(occdeg,x))==n]
    cols=sorted(k for k in range(256) if k.bit_count()==n);a=np.zeros((len(cols),len(cases)),int);b=a.copy();den=[]
    for j,r in enumerate(cases):
        d,states=tensor(r);den.append(d)
        for k,p,s in states:
            v=(a,b)[p%2];v[cols.index(k),j]+=s*(-1 if p>=2 else 1)
    assert np.array_equal(a.T@a+b.T@b,np.diag([2**n for n in den])) and not np.any(a.T@b-b.T@a)
    return cases,cols,a,b,den
def operator():
    cases,cols,a,b,den=layer(5);M3,A,K=matrices();ids=[M3.index(255^k) for k in cols]
    sign=np.array([side(255^k,k) for k in cols],int);inv=(11*np.eye(56,dtype=int)-K)[np.ix_(ids,ids)]*sign[None,:]*sign[:,None]
    re=a.T@inv@a+b.T@inv@b;im=a.T@inv@b-b.T@inv@a
    cs7,cc,u,v,d7=layer(7);raiseop=np.zeros((len(cs7),len(cases)),int)
    for j,seq in enumerate(cases):
        for f,m in enumerate(seq):
            if m==1:
                m2=list(seq);m2[f]=2;raiseop[cs7.index(tuple(m2)),j]+=1
    # Independent normalization of the raising map in the real chiral
    # basis: its positive square must be precisely B_n B_n^T.
    G=raiseop.T@raiseop;loc=A[0][np.ix_(ids,ids)]*sign[None,:]*sign[:,None]
    assert not np.any(a.T@loc@b-b.T@loc@a)
    assert all((a.T@loc@a+b.T@loc@b)[j,k]==G[j,k]*2**((den[j]+den[k])//2) for j,k in product(range(56),repeat=2))
    out=[]
    for h,seq7 in enumerate(cs7):
        for k,seq in enumerate(cases):
            fac=sum(F(int(raiseop[h,j])*int(re[j,k]),2**((den[j]+den[k])//2)) for j in range(56))
            fi=sum(F(int(raiseop[h,j])*int(im[j,k]),2**((den[j]+den[k])//2)) for j in range(56))
            assert not fi
            if not fac:continue
            dif=[s.bit_count()-r.bit_count() for s,r in zip(seq7,seq)]
            assert len(set(dif))==1
            rest=[2-r.bit_count() for r in seq]
            sgn=(-1)**sum((s.bit_count()+r.bit_count())*(5*(f+1)+sum(rest[:f])) for f,(s,r) in enumerate(zip(seq7,seq)))
            out.append((seq,seq7,2+dif[0],-F(7,18)*fac*sgn))
    return out
def main():
    rows=operator()
    return dict(real_matrix=True,raising_gram_verified=True,nonzero=len(rows),
                sector_counts=dict(Counter(r[2] for r in rows)),
                entries=[[list(r),list(s),b,str(c)] for r,s,b,c in rows])
if __name__=='__main__':print(json.dumps(main(),indent=2))
