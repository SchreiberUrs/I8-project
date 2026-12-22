"""Exact first x-adic Ward symbol in the GL4 highest / Spin7 scalar component.
Basis objects are x_k, one ordered Clifford bilinear, an alternating v blade
J, and a multiset of four-vector Gram entries. Exterior eta and commuting c
are kept distinct. Coefficients and extremal-projector operations are over Q.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,combinations_with_replacement,product
from math import factorial
import time,json
from A0006_benchmark import controls,memory

W=(3,3,2,2)
G=list(combinations_with_replacement(range(4),2))
def ts(s):return (-1)**(s*(s+1)//2)
def canon(k,I,J,g):
    if len(set(J))<len(J):return None,0
    sign=(-1)**sum(x>y for t,x in enumerate(J) for y in J[t+1:])
    if len(I)==2:
        sw=-ts(len(J))
        if I[0]==I[1] and sw==-1:return None,0
        if I[0]>I[1]:sign*=sw
    return (k,tuple(sorted(I)),tuple(sorted(J)),tuple(sorted(g))),sign
def add(out,key,coef):
    k,s=key
    if s:
        out[k]+=coef*s
        if not out[k]:del out[k]
@cache
def grams(deg,a=0):
    if min(deg)<0:return ()
    if a==len(G):return ((),) if not any(deg) else ()
    i,j=G[a];v=list(deg);out=[]
    for t in range(min(deg[i],deg[j])+1):
        if min(v)<0:break
        out.extend((a,)*t+e for e in grams(tuple(v),a+1))
        v[i]-=1;v[j]-=1
    return tuple(out)
def basis(ghost):
    p=2-ghost;b=9+ghost
    for k in range(4):
        for I in combinations_with_replacement(range(4),p):
            for s in range(b%2,5,2):
                if p==0 and ts(s)!=1:continue
                if p==2 and I[0]==I[1] and ts(s)==1:continue
                for J in combinations(range(4),s):
                    deg=tuple(w+(i==k)-I.count(i)-J.count(i) for i,w in enumerate(W))
                    for g in grams(deg):yield k,I,J,g
@cache
def act_row(row,a,b):
    k,I,J,g=row;out=defaultdict(int)
    if k==a:add(out,canon(b,I,J,g),-1)
    for seq,pos in [(I,1),(J,2)]:
        for t,v in enumerate(seq):
            if v==b:
                arg=list(row);arg[pos]=seq[:t]+(a,)+seq[t+1:];add(out,canon(*arg),1)
    for t,e in enumerate(g):
        for p,v in enumerate(G[e]):
            if v==b:
                pair=tuple(sorted((G[e][1-p],a)))
                add(out,canon(k,I,J,g[:t]+(G.index(pair),)+g[t+1:]),1)
    return tuple(out.items())
def act(z,a,b):
    out=defaultdict(Q)
    for row,c in z.items():
        for ix,q in act_row(row,a,b):out[ix]+=c*q
    return {k:c for k,c in out.items() if c}
def linear(out,v,m):
    for k,x in v.items():
        out[k]=out.get(k,0)+m*x
        if not out[k]:del out[k]
def extremal(z):
    # A normal ordering of positive roots, applied right-to-left.
    for a,b in reversed([(a,b) for b in range(1,4) for a in range(b)]):
        u=z.copy();ret=z.copy();coef=Q(1)
        for t in range(1,16):
            u=act(u,a,b)
            if not u:break
            r=u
            for _ in range(t): r=act(r,b,a)
            coef/=-t*(W[a]-W[b]+b-a+t)
            linear(ret,r,coef)
        else:raise AssertionError('weight string')
        z=ret
    assert all(not act(z,i,i+1) for i in range(3))
    return z
def reduce(z,rows):
    z=z.copy()
    for k,v in rows.items():
        if k in z:linear(z,v,-z[k])
    return z
def insert(z,rows):
    z=reduce(z,rows)
    if not z:return
    k=min(z);c=z[k];rows[k]={a:Q(b,c) for a,b in z.items()}
def word(out,row,q,head,J,I,ghost):
    k,_,_,g=row
    for V,gg,sign in [( (head,)+J,g,1)]+[(J[:j]+J[j+1:],g+(G.index(tuple(sorted((head,v)))),),(-1)**(1+j))
                                         for j,v in enumerate(J)]:
        if ghost==2 and ts(len(V))!=1:continue
        add(out,canon(k,I,V,gg),q*sign)
def d(z):
    out=defaultdict(Q)
    for row,q in z.items():
        k,I,J,g=row
        if len(I)==2:
            word(out,row,-q,I[0],J,(I[1],),1)
            word(out,row,q*ts(len(J)),I[1],J,(I[0],),1)
        else:word(out,row,-q*ts(len(J)),I[0],J,(),2)
    return out
def main():
    import random
    start=time.perf_counter_ns();out={};bases=[]
    for g,dim in enumerate((6,5,1)):
        controls();B=list(basis(g));random.Random(31415+g).shuffle(B);rows={};t=0
        for t,row in enumerate(B,1):
            insert(extremal({row:Q(1)}),rows)
            if len(rows)==dim:break
        assert len(rows)==dim
        bases.append(rows);out[g]=dict(torus_spin_scalars=len(B),highest=dim,probes=t,
                                      pivot_rows=[str(k) for k in rows])
    mats=[];ranks=[]
    for i in range(2):
        im={};cols=[]
        for v in bases[i].values():
            z=d(v);assert not (i==0 and d(z))
            assert all(not act(z,j,j+1) for j in range(3))
            col=[]
            for k,b in bases[i+1].items():
                x=z.get(k,0);col.append(str(x));linear(z,b,-x)
            assert not z
            cols.append(col);insert({j:Q(s) for j,s in enumerate(col) if Q(s)},im)
        mats.append(cols);ranks.append(len(im))
    print(json.dumps(dict(blocks=out,columns=mats,ranks=ranks,H1=5-sum(ranks),
                          wall_ns=time.perf_counter_ns()-start,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()

