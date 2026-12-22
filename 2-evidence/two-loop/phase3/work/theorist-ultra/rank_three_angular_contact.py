"""An ordered gauge-invariant D^10 F^10 test of the fixed seven-plane angular comparison."""
from rank_three_angular_fields import *
from itertools import permutations
from random import Random
from functools import cache
from math import prod
import numpy as np,sys
def red(v,p):
    q=Q(v);return q.numerator*pow(q.denominator,-1,p)%p
def components(f):
    for m,v in f.items():
        inds=tuple(i for i in range(11) if m>>i&1)
        for s in permutations(inds):
            yield s,v*(-1)**sum(a>b for j,a in enumerate(s) for b in s[j+1:])
def owd(F,p):
    z=np.zeros((11,11),dtype=np.int64 if p else object)
    for (i,j),v in components(F):z[i,hc.r.dual(j)]=red(v,p) if p else v
    return z
def matrices(A,v,p):
    f=ivec(v,A)
    return [owd(ivec(e,f),p) for e in E]
def contract(tests,T,p):
    out=np.zeros((11,11),dtype=np.int64 if p else object)
    for seq,v in components(T):
        z=tests[0][seq[0]]
        if not z.any():continue
        for A,j in zip(tests[1:],seq[1:]):
            if not A[j].any():break
            z=z@A[j]
            if p:z%=p
        else:out+=z*(red(v,p) if p else v)
    return out%p if p else out
def matvec(M,v,p):
    a=sum((A*(red(x,p) if p else x) for A,x in zip(M,v) if x),np.zeros((11,11),dtype=np.int64 if p else object));return a%p if p else a
class Sample:
    def __init__(self,row,j,x,s,t,p,o=0):
        K,C=geom(row,j,x,s,t,split=(x or 1),o=o);self.K=K;self.p=p;self.s=s;self.M={};self.ff=[wedge(k,c) for k,c in zip(K[:8],C[:8])]
        self.hard=[[wedge(k,f) for f in c] for k,c in zip(K[8:],C[8:])]
    def read(self,pre,ds,perm,chart):
        p=self.p;K=self.K;M=[]
        for i,b in zip(perm,pre):
            if (i,b) not in self.M:self.M[i,b]=matrices(self.ff[i],K[b],p)
            M.append(self.M[i,b])
        if chart=='main':a,b,fac=U,W,1
        else:a,b,fac=n,add(u,scale(-self.s,ell)),-1/(2*self.s)
        g=lambda M,v:matvec(M,v,p)
        if chart=='main':N=g(M[6],a)@g(M[7],b)+g(M[6],b)@g(M[7],a)
        else:N=g(M[6],a)@g(M[7],a)+(red(fac,p) if p else fac)*(g(M[6],b)@g(M[7],b))
        if p:N%=p
        if not N.any():return 0
        out=0
        for j,k in [(0,1),(1,0)]:
            A=contract(M[:4],self.hard[0][j],p);Y=ivec(K[ds[1]],ivec(K[ds[0]],self.hard[1][k]))
            if not A.any() or not Y:continue
            B=contract(M[4:6],Y,p)
            out+=np.trace(((A@B)%p if p else A@B)@N)
        return int(out%p) if p else out
def search():
    rng=Random(584371);p=1009
    for r,j in [(0,0),(83,2),(184,1),(17,3)]:
        m=Sample(r,j,0,Q(0),1,p)
        for it in range(900):
            prm=list(range(8));rng.shuffle(prm);pre=[rng.choice((8,8,9,9,*range(8))) for i in range(8)];ds=rng.sample(range(8),2)
            v=m.read(pre,ds,prm,'main')
            if v:print('control',r,j,it,pre,ds,prm,v,flush=True);return (r,j,pre,ds,prm)
    raise ValueError('no control')
if __name__=='__main__':search()

