"""Recover the true five-wave body at an arbitrary rational six-plane triple pole."""
from itertools import combinations
from math import isqrt,prod
from pathlib import Path
import json,sys
import numpy as np
import seven_ward_line as W
import six_chirality_transform as CH
from five_cut_field import Quadratic,Elem
D=W.D;T=W.T;M=W.M;P=W.P;Q=W.Q;N=M.S.N;J=T.J2

def cov(A,X):
    _,ix=N.rr(A.T);assert len(ix)==A.shape[1]
    v=N.inv(A[ix])@X[ix];assert np.array_equal(A@v,X);return v

def pf(B):return B[0,1]*B[2,3]-B[0,2]*B[1,3]+B[0,3]*B[1,2]

def orient(L,flip=False):
    pairs=list(combinations(range(4),2))
    k=P.kernel([[D.pp(L,i)[a,b] for a,b in pairs] for i in range(5)])
    assert len(k)==2
    mats=[]
    for v in k:
        h=np.zeros((4,4),dtype=object)
        for (i,j),x in zip(pairs,v):h[i,j]=x;h[j,i]=-x
        mats.append(h)
    x,y=mats
    if not pf(y):y=y+x
    if not pf(y):y=x+2*mats[1]
    if not pf(y):
        # Both basis vectors null and their cross term nonzero.
        x,y=mats[0],mats[0]+mats[1]
    c,a=pf(x),pf(y);b=pf(x+y)-a-c;disc=Q(b*b-4*a*c);assert a and disc
    dn,dd=disc.numerator,disc.denominator
    if dn>=0 and isqrt(dn)**2==dn and isqrt(dd)**2==dd:root=Q(isqrt(dn),isqrt(dd))
    else:root=Quadratic(disc,0)(0,1)
    if flip:root=-root
    r,s=(-b+root)/(2*a),(-b-root)/(2*a)
    ks=[N.ker(x+y*u) for u in (r,s)];assert all(len(o)==2 for o in ks)
    G=np.vstack(ks).T
    G[:,0]=G[:,0]/N.det(G);assert N.det(G)==1
    return G

def canon(p,m,flip=False,twist=None):
    G=orient(p,flip)
    if twist is not None:G=G@twist
    l=N.inv(G)@p;t=G.T@m
    A=[];B=[];gs=[];hs=[]
    for i in range(5):
        z=T.block(l,i)
        a=N.ker(z[2:])[0];b=N.ker(z[:2])[0]
        mat=np.column_stack((a,b));mat[:,1]=mat[:,1]/N.det(mat)
        zz=z@mat;assert not any(zz[2:,0]) and not any(zz[:2,1])
        A.append(tuple(zz[:2,0]));B.append(tuple(zz[2:,1]))
        gs.append(mat);hs.append(cov(T.block(t,i),P.O0[:4,:4].T@zz))
        assert N.det(gs[-1])==N.det(hs[-1])==1
    rv=T.c4.residual_vector(A,B);u=next(y for y in T.c4.dual(A,B) if T.c4.dot(rv,y));u=T.m.scale(u,1/T.c4.dot(rv,u))
    R=np.zeros((2,10),dtype=object);R[0,::2]=rv;R[1,1::2]=u
    assert np.array_equal(R@T.little(5)@R.T,J)
    return A,B,R,gs,hs

def makeplane(B):
    a=next(row for row in B if any(row))
    return np.column_stack((a,M.comp(a,B)))

def shrink(B,z):
    # An arbitrary number of same-species detector rows, with the cofactor retained.
    def H(i,j):return N.det(np.vstack((B[:,:6],z[i][:6],z[j][:6])))
    G=makeplane(sum((D.pp(B,i) for i in range(3)),0*D.pp(B,0)))
    l=np.column_stack((G,B[:,6:]));zz=[]
    pair=next(((i,j) for i,j in combinations(range(len(z)),2) if H(i,j)),None)
    if not pair:return l,[],0
    i,j=pair;h=H(i,j)
    for k in range(len(z)):
        if k in pair:continue
        v=z[k]-z[i]*(H(k,j)/h)-z[j]*(H(i,k)/h)
        s=-J@M.coords(G,B[:,:6]@T.little(3)@v[:6])
        w=np.concatenate((s,v[6:]));assert not any(l@T.little(5)@w);zz.append(w)
    return l,zz,(-1)**(i+j-1)*h

def read(p,m,rows,C,flip=False,twist=None,both_orders=False):
    labels=list(C)+[i for i in range(7) if i not in C];ix=[2*i+j for i in labels for j in (0,1)]
    p,m=p[:,ix],m[:,ix];inputs=[shrink(B,[z[ix] for z in us]) for B,us in zip((p,p,m,m),rows)]
    a,b,R,g,h=canon(inputs[0][0],inputs[2][0],flip,twist)
    small=[]
    for (B,zz,hh),gs in zip(inputs,(g,g,h,h)):
        xx=[]
        for z in zz:
            u=np.concatenate([z[2*i:2*i+2]@gs[i] for i in range(5)])
            xx.append(u@T.little(5)@R.T@(-J))
        small.append(xx)
    cl,r4,D5=[CH.read(f,small,2) for f in CH.five(a,b)]
    factor=-prod(v[2] for v in inputs);pi=T.pi(p)
    vals=[factor*(D5+pi*r4)]
    if both_orders:vals.extend((factor*(D5/pi+pi*cl),factor*r4))
    for i,val in enumerate(vals):
        if isinstance(val,Elem):assert not val.b;vals[i]=val.a
    return vals if both_orders else vals[0]

def main(limit=35):
    sys.set_int_max_str_digits(100000)
    p,m,g,h,a,c,d,seed,ms,sl,rng=W.line_fixture();rows=[M.tests(B,rng,3) for B in (p,p,m,m)]
    path=P.root/'seven-ward-line-central-triples.json'
    db=json.loads(path.read_text()) if path.exists() else dict(seed=seed,values=[])
    for i,C in enumerate(W.cuts[21:],21):
        if i-21<len(db['values']) or i>=21+limit:continue
        z=-ms[i]/sl[i];l,t=p+z*p@g,m+z*m@h
        rr=[[row+z*row@G for row in us] for us,G in zip(rows,(g,g,h,h))]
        v=read(l,t,rr,C);assert v
        if i in (21,24):assert read(l,t,rr,C,True)==v
        db['values'].append(str(v));path.write_text(json.dumps(db,separators=(',',':')))
        print(i-20,'of 35',len(str(v)),'characters',flush=True)
    if len(db['values'])==35:
        db['sum_at_origin']=str(sum(Q(x)/v for x,v in zip(db['values'],ms[21:])))
        path.write_text(json.dumps(db,separators=(',',':')))

if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 35)
