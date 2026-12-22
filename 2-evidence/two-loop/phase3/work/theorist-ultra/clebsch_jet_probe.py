"""Evaluate closed simple four-dimensional jets on the released binary and the independently sewn classical source."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
from collections import Counter
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import comb,prod
import ast,sys
from time import monotonic
import numpy as np
from neutral_sewn_factor import SEWN,SEWN_HASH,sha256,hc,graphs as source_graphs
from neutral_merged_symbol import graphs as upper_graphs,gz
from clebsch_upper_projection import pf

pairs=list(combinations(range(4),2));dual=[5,4,3,2,1,0];sgn=np.array([1,-1,1,1,-1,1],np.int64)
@lru_cache(None)
def inds(d):return tuple(combinations_with_replacement(range(4),d))
@lru_cache(None)
def lookup(d):return {x:i for i,x in enumerate(inds(d))}
@lru_cache(None)
def expansion(d):return np.array([lookup(d)[tuple(sorted(x))] for x in product(range(4),repeat=d)])
@lru_cache(None)
def cuts(I):
    cc=Counter(I);out=[]
    for mask in product(*(range(cc[i]+1) for i in range(4))):
        x=tuple(i for i,n in enumerate(mask) for _ in range(n))
        y=tuple(i for i,n in enumerate(mask) for _ in range(cc[i]-n))
        out.append((x,y,prod(comb(cc[i],n) for i,n in enumerate(mask))))
    return out
@lru_cache(None)
def plan_function():
    assert sha256(SEWN.read_bytes()).hexdigest()==SEWN_HASH
    with hc.ZipFile(SEWN) as z:tree=ast.parse(z.read("physical-fixtures/night_gram_graph_eval.py").decode())
    tree.body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=="plan"]
    ns={"lru_cache":lru_cache};exec(compile(tree,"pinned-public-tensor-plan","exec"),ns)
    return ns["plan"]

def dense(z,d):return z[:,expansion(d)].reshape((len(z),)+(4,)*d)
def randjets(n,first=0):
    fs={};gs={}
    for j in range(n):
        rng=np.random.default_rng(75539+59*(j+first))
        for d in range(1,8):
            for I in inds(d):
                for fam in (fs,gs):
                    if I not in fam:fam[I]=np.zeros(n,np.int64)
                    fam[I][j]=rng.integers(-1,2)
    return fs,gs

def exponentials(k,p):
    k,p=np.asarray(k,dtype=np.int64),np.asarray(p,dtype=np.int64)
    def build(v):return {I:np.array([np.prod(v[:,I],axis=1).sum()],np.int64) for d in range(1,8) for I in inds(d)}
    return build(k),build(p)

class Jets:
    def __init__(self,fg,prime):
        f,g=fg;n=self.n=len(f[(0,)]);self.raw=[];self.tensor={};self.prime=prime
        for d in range(7):
            z=np.zeros((n,len(inds(d)),6),np.int64)
            for k,I in enumerate(inds(d)):
                for x,y,m in cuts(I):
                    xx=[tuple(sorted(x+(i,))) for i in range(4)];yy=[tuple(sorted(y+(i,))) for i in range(4)]
                    for j,(a,b) in enumerate(pairs):
                        z[:,k,dual[j]]+=sgn[j]*m*(f[xx[a]]*g[yy[b]]-f[xx[b]]*g[yy[a]])
            self.raw.append(z)
            if d>5:continue
            t=np.zeros((n,4,4)+(4,)*d,dtype=float)
            for j,(a,b) in enumerate(pairs):
                w=dense(z[:,:,j],d);t[:,a,b]=w;t[:,b,a]=-w
            self.tensor[d]=t%prime if prime else t
        self.end={};self.components=[{} for _ in range(6)]
        for d in range(2,7):
            for j in range(6):
                self.components[j][d]=dense(self.raw[d][:,:,j],d).astype(float)
                if prime:self.components[j][d]%=prime
            self.end[d]=-dense(np.einsum('nsi,ni->ns',self.raw[d],self.raw[0][:,0,dual]*sgn),d).astype(float)
            if prime:self.end[d]%=prime

    def value(self,g,root):
        deg,rd,ops,_=plan_function()(tuple(g));v=[self.tensor[d] for d in deg]+[root[rd]]
        for i,j,pi,pj,n,m,k,rank in ops:
            x=v[i].transpose(pi).reshape(self.n,n,m);y=v[j].transpose(pj).reshape(self.n,m,k)
            if self.prime:assert m*(self.prime-1)**2<2**53
            q=x@y
            if self.prime:q%=self.prime
            else:assert np.max(abs(q))<2**53
            v.append(q.reshape((self.n,)+(4,)*rank))
        return v[-1].reshape(self.n).astype(np.int64)

def calc(fg,p):
    J=Jets(fg,p);G=upper_graphs().reshape(-1,12);A=np.array([J.value(g,J.end) for g in G]).T
    S,weights=source_graphs();g0=S[0][:4]
    left=np.array([J.value(g0,c) for c in J.components]).T
    source=np.zeros(J.n,np.int64)
    for w,gg in zip(weights,S):
        if not w:continue
        g=[i-3 for i in gg[4:]]
        right=np.array([J.value(g,c) for c in J.components]).T
        source+=w*(left*right[:,dual]*sgn).sum(axis=1)
    if not p:return A,source
    pos=source*pow(80,-1,p)%p
    star=np.array([pf(s,p) for s in gz("local-data")["particular"]],np.int64)
    assert np.array_equal(A@star%p,pos)
    return A,pos
def main():
    p=1009;st=monotonic();n=int(sys.argv[1]) if len(sys.argv)>1 else 2
    if n==0:
        from clebsch_three_readings import unit
        f=exponentials([unit(0),unit(1)],[unit(2),unit(3)])
        A,pos=calc(f,p);T=np.load(hc.HERE/"clebsch-four-mode-symbol.npz")["binary"]
        assert np.array_equal(A[0],T.sum(axis=(0,1))%p)
    else:A,pos=calc(randjets(n),p)
    from clebsch_upper_projection import Projection,cov
    pr=Projection(p);b,u=pr.project(A)
    print("n, ranks local, homogeneous, relative, all upper, upper with source, pos",n,[cov.rank(x,p) for x in (A,A@pr.K,b,np.column_stack((b,u)),np.column_stack((b,u,pos)))],pos[:5],round(monotonic()-st,2),flush=True)
if __name__=="__main__":main()

