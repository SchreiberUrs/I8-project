"""Ordered Schwinger-time moments at three hard and four soft physical waves.

The optional SUSY numerator is the linear external variation of the selected
ordinary metric Hessian on soft leg 2. These are raw UV components. The four
radial exponents on an arc do not themselves perform a Spin(7)/Tate projection.
"""
from A0007_polarized import fs,cuts,ROUTE
from A0007_interval_master import chart,split,simplex,finish,radial,rising,fmpz_mpoly_ctx
from A0006_benchmark import controls,memory
from A0006_seven_markings import SIG,sl,nullbasis,np,G,EYE
from fractions import Fraction as Q
from math import factorial as fac,prod,lcm
from itertools import combinations,product
from functools import cache
from collections import defaultdict
from pathlib import Path
import time,json,sys,hashlib
HARD=(0,3,5);SOFT=(1,2,4,6);zero=(0,0,0,0)
unit=[tuple(int(i==j) for i in range(4)) for j in range(4)]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mat(a,b):return tuple(i*j for i in a for j in b)
def mul(c,a):return tuple(c*i for i in a)
def dot(a,b):return 2*(a[0]*b[3]+a[3]*b[0]-a[1]*b[2]-a[2]*b[1])
def emb(v):
    basis=[nullbasis(0),nullbasis(1),mul(-1,nullbasis(1,True)),nullbasis(0,True)]
    return tuple(sum(x*y for x,y in zip(v,col)) for col in zip(*basis))
def frame():
    # Two-spinor outer products maintain the exact null equations through
    # every transverse recoil and never require division by a soft momentum.
    hb=[(1,0),(0,1),(-1,-1)];la=[(1,2),(-2,1),(3,-1),(1,3)]
    rb=[(1,2),(2,-1),(-1,3),(3,1)]
    p=[zero]*7;d=[[zero]*7 for _ in SOFT];u=[None]*7
    for j,i in enumerate(HARD):
        p[i]=mat((1,0),hb[j]);u[i]=mat((j-2,j+1),hb[j])
    for j,i in enumerate(SOFT):
        d[j][i]=mat(la[j],rb[j])
        for h in (0,1):d[j][HARD[h]]=mul(-rb[j][h],mat(la[j],hb[h]))
        u[i]=mat((j+2,2*j-1),rb[j])
    for row in [p]+d:assert all(sum(x)==0 for x in zip(*row))
    for i in range(7):
        v=[p[i]]+[row[i] for row in d]
        assert all(dot(a,b)==0 for a in v for b in v)
        assert dot(u[i],u[i])==0 and all(dot(a,u[i])==0 for a in v)
    return p,d,u
def matrices(p,d):
    X={};K={}
    def total(row,mask):return tuple(sum(row[i][j] for i in range(7) if mask>>i&1) for j in range(4))
    sums=[[total(row,m) for m in range(128)] for row in [p]+d]
    assert all(dot(v,v)==0 for v in sums[0])
    for j in range(4):
        X[unit[j]]=tuple(2*dot(a,b) for a,b in zip(sums[0],sums[j+1]))
        assert all(dot(a,a)==0 for a in sums[j+1])
        for k in range(j):
            K[add(unit[j],unit[k])]=tuple(2*dot(a,b) for a,b in zip(sums[j+1],sums[k+1]))
    arrays={}
    for e,coeff in (X|K).items():
        P,scale=fs(ROUTE,coeff);assert scale==1
        if P:arrays[e]=P
    return arrays
def wick(p,d,u,susy,alpha):
    # Six hard slots are paired; all eight explicit shifts must lie on the
    # four soft slots because the hard Hessian is first on each path.
    A=fmpz_mpoly_ctx.get(('A','B','C'));a,b,c=A.gens()
    W=-8*a*b*c*dot(u[0],u[3])*dot(u[0],u[5])*dot(u[3],u[5])
    assert W
    vbar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    for k in range(5,10):vbar=vbar@G[k]
    chi=sl(emb(d[1][2]))@sl(emb(u[2]))@(np.arange(32)*7%13-6)
    def R(q):return int(vbar@sl(emb(q))@chi)
    assert not np.any(sl(emb(u[2]))@chi) and not np.any(sl(emb(d[1][2]))@chi)
    N={zero:1}
    for path in ROUTE:
        prev=[]
        for i in path:
            if i in SOFT:
                before=[tuple(sum(row[k][j] for k in prev) for j in range(4)) for row in [p]+d]
                for slot in (0,1):
                    L={e:(R(v) if susy and slot==1 and i==2 else dot(u[i],v))
                       for e,v in zip([zero]+unit,before)}
                    NN=defaultdict(int)
                    for s,q in N.items():
                        for e,z in L.items():
                            m=add(s,e)
                            if z and all(a<=b for a,b in zip(m,alpha)):NN[m]+=q*z
                    N={m:x for m,x in NN.items() if x}
            prev.append(i)
    assert N
    return N,{tuple(map(int,e)):int(z) for e,z in W.terms()}
def forest_products(keys,N,alpha,r):
    # Only multi-indices which can contribute to this one coefficient are kept.
    # Each unordered list of selections carries its exact exponential multinomial.
    x=sorted(keys);res=[]
    def rec(pos,left,need,indices,den):
        if not left:
            if need in N:res.append((tuple(indices),fac(r)//den*N[need]))
            return
        if pos==len(x) or sum(need)<left:return
        e=x[pos];cap=min([left]+[a//b for a,b in zip(need,e) if b])
        for n in range(cap+1):
            rec(pos+1,left-n,sub(need,mul(n,e)),indices+([(pos,n)] if n else []),den*fac(n))
    rec(0,r,alpha,[],1)
    return x,res
def moments(P,route,alpha,N,r,method):
    ctx,edge,iv,chains,d=chart(route,HARD);O=ctx.constant(1);Z=ctx.constant(0)
    groups=tuple(g for g,h in iv);gaps={j:h for g,h in iv for j in g}
    xx,terms=forest_products(P.keys(),N,alpha,r);assert terms
    pol=[]
    for e in xx:
        s=split(P[e],edge,ctx,d)
        assert all(all(a<=b for a,b in zip(ex,e)) for ex in s)
        pol.append({ex:coef*prod((gaps[j]**a for j,a in enumerate(ex) if a),start=O) for ex,coef in s.items()})
    powers=list(product(*(range(k+1) for k in alpha)))
    if method=='cubature':
        from flint import fmpq_mat,fmpq
        # Polynomial interpolation against exact ordered-simplex moments.
        M=fmpq_mat([[prod(v**a for v,a in zip(node,e)) for node in powers] for e in powers])
        rhs=fmpq_mat([[fmpq(1,simplex(groups,e))] for e in powers]);weights=M.solve(rhs)
        weights=[Q(str(z)) for z in weights.entries()]
        den=lcm(*(z.denominator for z in weights));acc=Z;live=0
        for node,w in zip(powers,weights):
            if not w:continue
            controls();live+=1
            base=[sum((coef*prod(v**a for v,a in zip(node,ex)) for ex,coef in f.items()),Z) for f in pol]
            @cache
            def pw(j,a):return base[j]**a
            sample=sum((weight*prod((pw(j,a) for j,a in wds),start=O) for wds,weight in terms),Z)
            acc+=int(w*den)*sample
    else:
        # Algebraic coefficient contraction in the passive offsets. The bound
        # on each offset persists under products in the specified soft grade.
        def prodpoly(A,B):
            C={}
            for a,y in A.items():
                for b,z in B.items():
                    e=add(a,b);C[e]=C.get(e,Z)+y*z
            return C
        @cache
        def powers_of(j,a):
            if a==1:return pol[j]
            return prodpoly(powers_of(j,a-1),pol[j])
        DD={e:simplex(groups,e) for e in powers};den=lcm(*DD.values());acc=Z;seen=set()
        for wds,weight in terms:
            controls();H={zero:O}
            for j,n in wds:H=prodpoly(H,powers_of(j,n))
            seen.update(H);acc+=weight*sum(((den//DD[e])*val for e,val in H.items()),Z)
        live=len(seen)
    acc*=prod((h**len(g) for g,h in iv),start=O)
    T=finish(acc,den,chains,ctx,route,r,3*r)
    return T,dict(forest_assignments=len(terms),passive_terms_or_nodes=live,box=len(powers),open_polynomial_terms=len(acc))
def period(T,W,r=6):
    ans=Q(0)
    for (a,b),z in T.items():
        A=a+4;B=b+3;C=3*r-a-b+3
        for (h,j,k),c in W.items():
            ans+=z*c*rising(A,h)*rising(B,j)*rising(C,k)*radial(31,A+h,B+j,C+k)
    return Q(840,8*fac(r))*ans
def trial(alpha,susy,method):
    controls();t=time.process_time_ns();b=time.perf_counter_ns()
    p,d,u=frame();P=matrices(p,d);N,W=wick(p,d,u,susy,alpha)
    T,stage=moments(P,ROUTE,alpha,N,6,method);val=period(T,W);assert val
    digest=hashlib.sha256(repr(sorted(T.items())).encode()).hexdigest()
    return dict(alpha=alpha,susy=susy,method=method,period=str(val),path_moments=len(T),sha256=digest,
        stage=stage,cpu_ns=time.process_time_ns()-t,wall_ns=time.perf_counter_ns()-b,peak_RSS_bytes=memory())
def main():
    specs=[((2,1,2,2),False),((2,1,2,2),True),((3,2,2,2),True)]
    out=[]
    for alpha,s in specs:
        r=[trial(alpha,s,method) for method in ('cubature','coefficients')]
        assert r[0]['sha256']==r[1]['sha256'] and r[0]['period']==r[1]['period']
        out+=r
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
