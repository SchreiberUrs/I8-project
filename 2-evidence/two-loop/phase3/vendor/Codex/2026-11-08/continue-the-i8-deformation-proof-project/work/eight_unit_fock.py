"""Calibrate a physical one-leg five-plane Fock frame using complete four-plane external waves."""
from itertools import combinations,product
from math import prod
import json,random,sys
import numpy as np
import eight_three_five_sewing as X
E=X.E;A=X.A;T=X.T;P=X.P;Q=X.Q
p=1009
red=lambda x:A.mod(x,p)
ii=next(j for j in range(p) if j*j%p==p-1)
rt=next(j for j in range(p) if j*j%p==2)
ir=pow(rt,-1,p)
pairs=T.F.pairs
def occ(legs,s):return [(g>>(2*s))&3 for g in legs]
def pairrows(i,j,s,m):
    if m==0:return [(1,1),(2,s)]
    if m==1:return [(3,s)]
    if m==2:return [(0,1)]
    return [(1,1),(2,-s)]
def physical(l,t,occlegs):
    n=len(l);r=T.c4.residual_vector(l,t) if n==5 else None
    mats={};out={}
    for k in [0,1] if r else [0]:
        H=l.T if not k else np.vstack((l.T,r))
        mats[k]={sum(1<<i for i in a):X.N.det(H[:,a]) for a in combinations(range(n),2+k)}
    if n==5:
        p3=T.m.af.data(l,t)[2]
        zs=[{0:T.m.f5(l,t,o),255:-T.m.f5(t,l,o),**{i:v*[0,Q(-1,3),-p3/9][o] for i,v in E.B.phi.items()}} for o in range(3)]
    else:zs=[{0:T.m.f4(l,t,1)}]
    fac={}
    for s,(i,j,sg) in enumerate(pairs):
        olds=occ(occlegs,s);vals={}
        for tup in product(*(pairrows(i,j,sg,m) for m in olds)):
            h=[k for k,x in tup];a=sum((k&1)<<d for d,k in enumerate(h));b=sum((k>>1)<<d for d,k in enumerate(h))
            u,v=a.bit_count()-2,b.bit_count()-2
            if u not in mats or v not in mats:continue
            sign=(-1)**sum(bool(x&2) and bool(y&1) for d,x in enumerate(h) for y in h[d+1:])
            vals[u,v]=vals.get((u,v),0)+sign*prod(x for k,x in tup)*mats[u][a]*mats[v][b]
        fac[i,j]=vals
    # In a leg the reference vacuum has one physical generator in each octonionic pair.
    sg=(-1)**sum(s*sum(k.bit_count() for k in occ(occlegs,s)) for s in range(4))
    widths=[[1^((g>>(2*s))&3).bit_count()%2 for s in range(4)] for g in occlegs]
    sg*=(-1)**sum(row[j]*later[i] for a,row in enumerate(widths) for later in widths[a+1:] for j in range(4) for i in range(j))
    e=sum(map(sum,widths));assert not e%2
    for z in zs:
        val=[Q(0),Q(0)]
        for h,c in z.items():
            order=[k for i,j,s in pairs for k in (i,j) if h>>k&1]
            d=sum((h>>j)&1 for i,j,s in pairs)
            val[d%2]+=(-1)**(d//2)*c*E.parity(order)*prod(fac[i,j].get(((h>>i)&1,(h>>j)&1),0) for i,j,s in pairs)
        assert not val[1]
        out[len(out)]=sg*val[0]/2**(e//2)
    return list(out.values())
def frame(l,t):
    n=len(l);L=T.four(l,t)
    if n==4:return L
    r=T.c4.residual_vector(l,t);v=next(x for x in T.c4.dual(l,t) if T.c4.dot(r,x));v=T.m.scale(v,1/T.c4.dot(r,v))
    R=np.zeros((2,10),dtype=object);R[0,::2]=r;R[1,1::2]=v
    return np.vstack((L,R))
def raw(l,t):
    if len(l)==4:return [{0:1}]
    out=[{} for o in range(3)];U=np.array([[Q(1),Q(0)],[Q(0),Q(1)]],dtype=object)
    for b in range(3):
        sets=list(combinations(range(2),b))
        for xs in product(sets,repeat=4):
            v=T.fivebody(l,t,[[U[i] for i in ks] for ks in xs])
            m=sum(1<<(2*s+i) for s,ks in enumerate(xs) for i in ks)
            for z,c in zip(out,v):z[m]=c*Q(4)**(b-1)
    return out
def old(G,legs,arrays,dual=True):
    n=len(legs);d=2*n-8
    rr=G[4:]
    if dual and d:rr=(rr@T.little(n)@rr.T)@rr
    mats=[];seq=[]
    for s in range(4):
        a=occ(legs,s);cols=[2*i+j for i,u in enumerate(a) for j in range(2) if u>>j&1]
        b=len(cols)-4
        if b<0 or b>d:return [0]*len(arrays)
        seq.extend(8*(j//2)+2*s+j%2 for j in cols)
        mats.append({sum(1<<j for j in h):X.N.det(np.vstack((G[:4],rr[list(h)]))[:,cols]) for h in combinations(range(d),b)})
    if len({next(iter(a)).bit_count() for a in mats})!=1:return [0]*len(arrays)
    return [E.parity(seq)*sum(v*prod(mats[s].get((m>>(d*s))% (1<<d),0) for s in range(4)) for m,v in z.items()) for z in arrays]
def gen(n,b,rng):
    legs=[0]*n
    for s in range(4):
        for j in rng.sample(range(2*n),4+b):legs[j//2]|=1<<(2*s+j%2)
    return legs
def run():
    rng=random.Random(84732);rc=[]
    for n in (4,5):
        l,t=map(lambda a:np.array(a,dtype=object),T.m.frame(n,132))
        G=frame(l,t);zs=raw(l,t)
        for b in range(2*n-7):
            ct=[0]*len(zs)
            for h in range(400):
                legs=gen(n,b,rng);ref=physical(l,t,legs);vv=old(G,legs,zs)
                for s,(y,x) in enumerate(zip(ref,vv)):
                    assert x==y,(n,b,s,x,y)
                    if x:ct[s]+=1
            print(n,b,ct,flush=True);rc.append([n,b,ct])
    (P.root/'eight-unit-fock-calibration.json').write_text(json.dumps(rc))
if __name__=='__main__':run()
