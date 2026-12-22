"""Evaluate the normalized secondary-on-hook-kernel operator on exact polynomial jets."""
from functools import cache
from fractions import Fraction as Q
import json,sys,time
import numpy as np
import seven_collinear_tertiary as T
import seven_rank_one_batch as B
A=T.A;M=T.M;E=T.E;P=A.P
p=1009
dual=(2,3,0,1,4)
Y=B.Y

def scalar(x):
    x=Q(x);return int(x.numerator%p)*pow(int(x.denominator%p),-1,p)%p

def plus(r,k,v):
    if k in r:r[k]=(r[k]+v)%p
    else:r[k]=v%p

@cache
def variables(n):
    val,der=E.values(Y,n)
    jets=np.zeros((n,21,21),dtype=np.int64)
    jets[:,0,0]=val;jets[:,0,1:]=jets[:,1:,0]=der
    for k,(a,b) in enumerate(M.gp,n-10):
        for i,ii in enumerate(dual):
            jets[k,1+4*i+a,1+4*ii+b]+=1
            jets[k,1+4*ii+b,1+4*i+a]+=1
    return jets

@cache
def monomial(e):
    jets=variables(len(e));v=1
    g=np.zeros(20,dtype=np.int64);h=np.zeros((20,20),dtype=np.int64)
    for k,n in enumerate(e):
        if not n:continue
        a=int(jets[k,0,0]);d=jets[k,0,1:];h1=jets[k,1:,1:]
        b=pow(a,n,p);c=n*pow(a,n-1,p)%p
        b1=c*d;b2=c*h1
        if n>=2:b2=b2+n*(n-1)*pow(a,n-2,p)*np.outer(d,d)
        t=np.outer(g,b1)
        h=(b*h+v*b2+t+t.T)%p;g=(b*g+v*b1)%p;v=v*b%p
    j=np.empty((21,21),dtype=np.int64);j[0,0]=v;j[0,1:]=j[1:,0]=g;j[1:,1:]=h
    return j

def evaljets(block):
    v={}
    for pol,spin,norm in block:
        z=sum((scalar(x)*monomial(e) for e,x in pol.items()),np.zeros((21,21),dtype=np.int64))%p
        if not np.any(z):continue
        for k,c in spin.items():plus(v,k,scalar(Q(c)/norm)*z)
    for a in range(4):
        out={}
        for (mask,cm),z in v.items():
            for f in range(5):
                for b in range(4):
                    u=M.chi(mask,f,a,b)
                    if not u:continue
                    k=(u[0],cm);j=4*f+b+1
                    if k not in out:out[k]=np.zeros((21,21),dtype=np.int64)
                    val=out[k];sg=u[1]
                    if Y[f][b]:val+=Y[f][b]*sg*z
                    val[j]+=sg*z[0];val[:,j]+=sg*z[:,0]
        v={k:z%p for k,z in out.items() if np.any(z%p)}
    return v

@cache
def hw(cm,c,a,b):
    v={}
    for h,x in E.hookce(c,a,b).items():
        u=M.wedge(h,cm)
        if u:M.add(v,u[0],u[1]*x)
    return list(v.items())

def hook(v,matrix):
    out={}
    for (mask,cm),z in v.items():
        for f,ii in enumerate(dual):
            for a,b in M.pairs:
                u=M.chi(mask,ii,a,b)
                if not u:continue
                for c in range(4):
                    for k,x in hw(cm,c,a,b):
                        plus(out,(u[0],k),u[1]*x*(z[4*f+c+1,:] if matrix else int(z[4*f+c+1])))
    return {k:z for k,z in out.items() if np.any(z)}

def quotient(v,q,j):
    rem={};pr={}
    for (mask,cm),z in v.items():
        r,h=T.project(cm,q,j)
        for target,cs in ((rem,r),(pr,h)):
            for k,x in cs.items():plus(target,(mask,k),scalar(x)*z)
    return [{k:z for k,z in out.items() if np.any(z)} for out in (rem,pr)]

@cache
def tw(cm,c,d):
    out={}
    for m,x in T.symbol(c,d).items():
        u=M.wedge(m,cm)
        if u:M.add(out,u[0],scalar(x*u[1]))
    return list(out.items())

def tertiary(v,q,j,strict=True):
    hv=hook(v,True);r,prim=quotient(hv,q+2,j+3)
    if strict:assert not r,'source requires a hook-kernel combination'
    out=hook(prim,False)
    for (mask,cm),z in v.items():
        for c in range(4):
            for d in range(4):
                a=sum(int(z[4*f+c+1,4*ii+d+1]) for f,ii in enumerate(dual))%p
                if a:
                    for k,x in tw(cm,c,d):plus(out,(mask,k),a*x)
    if not strict:
        return ({k:int(z[0]) for k,z in r.items() if z[0]},quotient(out,q+3,j+6)[0])
    boundary={}
    for (mask,cm),x in out.items():
        for k,y in M.ce_d(cm).items():plus(boundary,(mask,k),y*x)
    assert not any(boundary.values()),'tertiary CE closure'
    r,_=quotient(out,q+3,j+6)
    for a in range(4):
        check,_=quotient(E.Q(r,Y,a),q+3,j+6)
        assert not check,'tertiary vertical closure'
    return r

def main(w):
    q,j=4,6
    for _,lam,pi,sig,pm,sm in A.specifications(q,w):
        for sj,s in enumerate(A.highest(lam,sig,q,j)):
            for pj,pol in enumerate(P.highest(lam,pi,pm)):
                block=P.paired(pol,s);v=evaljets(block)
                # Independent replay of every value and first derivative in the Fock jet.
                vv,der=E.evalblock(block,Y);vv,der,den=E.qtop(vv,der,Y,normalize='scale');fac=pow(den%p,-1,p)
                for i,cs in enumerate([vv]+der):
                    assert {k:int(z[0,i]) for k,z in v.items() if z[0,i]}=={k:int(x*fac%p) for k,x in cs.items() if x%p}
                z=tertiary(v,q,j);print(w,lam,sj,pj,'terms',len(v),len(z),flush=True)
                if z:
                    k=min(z);out=dict(type=w,prime=p,Y=Y,lam=lam,pi=pi,sigma=sig,spin=sj,poly=pj,row=k,value=int(z[k]),terms=len(z))
                    (A.root/f'seven-collinear-tertiary-{w[0]}-{w[1]}.json').write_text(json.dumps(out,indent=1));return

if __name__=='__main__':main(tuple(map(int,sys.argv[1:])) or (6,6))
