"""Resolve a single Fourier coefficient of a Clebsch field by the four unmerged endpoint evaluations."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from collections import Counter
from functools import lru_cache
from itertools import combinations,product,permutations
from math import prod,factorial
from time import monotonic
import sys,numpy as np
from neutral_merged_symbol import graphs as upper_graphs,gz
from clebsch_upper_projection import Projection,cov,pf
from neutral_pair_space import determinant,unit
@lru_cache(None)
def ordered_words(count):
    if not any(count):return [()]
    return [(i,)+s for i,n in enumerate(count) if n for s in ordered_words(tuple(v-int(k==i) for k,v in enumerate(count)))]
def sub(c,i,j):return tuple(z-int(k==i or k==j) for k,z in enumerate(c))
def tables(m,n):
    if len(m)==1:return [(tuple(n),)] if sum(n)==m[0] else []
    return [(s,)+v for s in product(*(range(k+1) for k in n)) if sum(s)==m[0] for v in tables(m[1:],tuple(k-j for k,j in zip(n,s)))]
def orientation(v):
    return (-1)**sum(a>b for k,a in enumerate(v) for b in v[k+1:]) if len(set(v))==4 else 0

class Factors:
    def __init__(self,nf,ng):
        self.nf=nf;self.ng=ng;self.di=list(combinations(range(nf+ng),4));ids={d:i for i,d in enumerate(self.di)}
        self.basis=[];self.codes={}
        def factor(terms):
            vec=[0]*len(self.di)
            for v in terms:
                sg=orientation(v)
                if sg:vec[ids[tuple(sorted(v))]]+=sg
            if not any(vec):return 0
            s=1 if next(v for v in vec if v)>0 else -1
            t=tuple(s*z for z in vec)
            if t not in self.codes:
                self.basis.append(t);self.codes[t]=len(self.basis)
            return s*self.codes[t]
        self.mode=[(i,nf+j) for i,j in product(range(nf),range(ng))]
        H=self.mode;self.t=np.array([[[factor([x+(u,v) for u in y for v in z]) for z in H] for y in H] for x in H],dtype=np.int32)
        self.d=np.array([[factor([x+y]) for y in H] for x in H],dtype=np.int32)
    def values(self,V):
        # Scalar basis determinants at an actual rational four-dimensional momentum frame.
        mm=np.array([[determinant(tuple(tuple(frame[i]) for i in q)) for q in self.di] for frame in V],np.int64)
        return mm@np.array(self.basis,dtype=np.int64).T

def margin(m,n,fac):
    nf,ng=len(m),len(n);G=upper_graphs(); block={}
    for i,j in combinations(range(nf),2):
      for r,s in combinations(range(ng),2):
        u=i*ng+r;v=j*ng+s;t=i*ng+s;y=j*ng+r;d=fac.d[u,v];assert d==-fac.d[t,y]
        # Each six-label assignment occurs once after cancelling the factorial normalization.
        F=ordered_words(sub(m,i,j));S=ordered_words(sub(n,r,s))
        ps=np.array([tuple(x*ng+y for x,y in zip(f,g)) for f in F for g in S],dtype=np.int16)
        for begin in range(0,len(ps),48):
          l=ps[begin:begin+48]
          for endpoint,c in [(u,-1),(v,-1),(t,1),(y,1)]:
            pp=np.column_stack((l,np.full(len(l),endpoint)))
            # Eliminate the zero determinant assignments before making the sorted product signature.
            factors=[fac.t[pp[:,k,None],pp[:,G[:,k,0]],pp[:,G[:,k,1]]] for k in range(6)]
            rr,cc=np.nonzero(np.logical_and.reduce([w!=0 for w in factors]))
            if not len(cc):continue
            vals=np.column_stack([f[rr,cc] for f in factors]+[np.full(len(rr),d)])
            signs=np.sign(vals).prod(axis=1)*c
            code=np.sort(abs(vals),axis=1)
            for g,word,sg in zip(cc,code,signs):
                key=tuple(map(int,word));z=block.setdefault(key,Counter());z[int(g)]+=int(sg)
    keys=[];entries=[]
    for k,z in block.items():
        live=[(g,c) for g,c in z.items() if c]
        if live:
            ix=len(keys);keys.append(k);entries.extend((g,ix,c) for g,c in live)
    return np.array(keys,np.int32).reshape(-1,7),np.array(sorted(entries),np.int64).reshape(-1,3)
def frames(n,nf,ng,first=0):
    out=[]
    for i in range(first,first+n):
        rng=np.random.default_rng(314189+137*i)
        f=[unit(0),unit(1)]+[tuple(map(int,rng.integers(-3,4,4))) for _ in range(nf-2)]
        g=[unit(2),unit(3)]+[tuple(map(int,rng.integers(-3,4,4))) for _ in range(ng-2)]
        out.append(f+g)
    return out
def evaluate(keys,matrix,values,p=None):
    result=np.zeros((len(values),len(upper_graphs())),np.int64)
    if not len(keys):return result
    graphs,idx,count=matrix.T
    groups=np.unique(graphs,return_index=True)[1].tolist()+[len(idx)]
    if not p:
        bound=max(sum(map(abs,map(int,count[a:b]))) for a,b in zip(groups,groups[1:]))
        assert int(abs(values).max())**7*bound<2**63
    for start in range(0,len(values),16):
        xx=values[start:start+16];vx=np.ones((len(xx),len(keys)),np.int64)
        for k in range(7):
            vx*=xx[:,keys[:,k]-1]
            if p:vx%=p
        for a,b in zip(groups,groups[1:]):
            result[start:start+len(xx),graphs[a]]=vx[:,idx[a:b]]@count[a:b]
    return result%p if p else result

def parse(v):return tuple(map(int,v.split(',')))
def main():
    m,n=map(parse,sys.argv[1:3]);ns=int(sys.argv[3]);st=monotonic();p=1009;fc=Factors(len(m),len(n))
    keys,mat=margin(m,n,fc);V=frames(ns,len(m),len(n));A=evaluate(keys,mat,fc.values(V),p)
    pr=Projection(p);b,u=pr.project(A)
    star=np.array([pf(x,p) for x in gz("local-data")["particular"]],np.int64);y=A@star%p
    rr=[cov.rank(z,p) for z in (A,A@pr.K,b,np.column_stack((b,u)),np.column_stack((b,u,y)))]
    print(m,n,"constituents",len(tables(m,n)),"features",len(keys),"ranks",rr,"s",round(monotonic()-st,2),flush=True)
if __name__=="__main__":main()

