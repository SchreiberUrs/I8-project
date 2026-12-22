"""Compact-octonion singly shifted 3321 read in track A's physical conventions."""
from A0010_3210_primitive import geometry,star,wedge,masks,side
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from functools import cache
from flint import fmpq_mat
import numpy as np,json
from pathlib import Path
TOP=255
def boundary_sign(a,b):return -1 if (a&((1<<b)-1)).bit_count()%2 else 1
def pack(x,hs):
    return x+sum((TOP^h)<<(8*(j+1)) for j,h in enumerate(hs))
def project_low(z):
    om,_=geometry();norm=sum(v*v for v in om[0].values());out=Counter()
    look={m:[(f,c) for f in om if (c:=f.get(m))] for m in masks(2)}
    for u,v in z.items():
        m=u&255;n=m.bit_count()
        if n<2:out[u]+=v*norm
        elif n==2:
            for f,c in look[m]:
                for h,s in f.items():out[u-m+h]+=v*c*s
    return {u:v for u,v in out.items() if v}
def seeds():
    om,_=geometry();cols=[]
    cols.append({pack(0,[0,0,0]):1})
    for j in range(3):
        z={}
        for i in range(8):
            h=1<<i;hh=[0]*3;hh[j]=h
            z[pack(h,hh)]=side(h,255^h)
        cols.append(z)
    for j,k in [(2,2),(0,1),(0,2),(1,2)]:
        z=Counter()
        for w in om:
            for a,v in w.items():
                for b,s in w.items():
                    u=tuple(i for i in range(8) if b>>i&1)
                    pieces=[([0,0,b],1)] if j==k else []
                    if j!=k:
                        for i,l,sign in [(u[0],u[1],1),(u[1],u[0],-1)]:
                            h=[0]*3;h[j]=1<<i;h[k]=1<<l;pieces.append((h,sign))
                    for hh,sgn in pieces:
                        t=sgn*v*s
                        for h in hh:t*=side(h,255^h)
                        z[pack(a,hh)]+=t
        cols.append({u:v for u,v in z.items() if v})
    return cols
def act(z,o,up):
    out=Counter()
    for u,v in z.items():
        for j in range(4):
            b=8*j+o;m=1<<b
            if bool(u&m)==up:continue
            if not up and j and ((u>>(8*j))&255).bit_count()<=(6,6,4)[j-1]:continue
            out[u^m]+=v*boundary_sign(u,b)
    return {u:v for u,v in out.items() if v}
def swap(z):
    out={}
    for key,v in z.items():
        x=key&255;a=key>>8&255;b=key>>16&255;c=key>>24
        out[x+(b<<8)+(a<<16)+(c<<24)]=(-1)**(a.bit_count()*b.bit_count())*v
    return out
def plus(z,y):
    a=Counter(z);a.update(y);return {k:v for k,v in a.items() if v}
def gram(cols):
    return fmpq_mat([[sum(c*b.get(k,0) for k,c in a.items()) for b in cols] for a in cols])
def null(A):
    mat,p=A.rref();fs=[];js=[]
    for i in range(p):js.append(next(j for j in range(mat.ncols()) if mat[i,j]))
    n=A.ncols()
    for j in range(n):
        if j not in js:
            v=[0]*n;v[j]=1
            for i,k in enumerate(js):v[k]=-mat[i,j]
            fs.append(v)
    return fmpq_mat(fs).transpose()
def bottom(z):
    om,_=geometry();ms=[masks(6),masks(6),masks(4)]
    missing=[[star(a) for a in om],[star(a) for a in om],[wedge(a,b) for i,a in enumerate(om) for b in om[i:]]]
    arr=np.zeros(tuple(map(len,ms)),np.int64);ids=[{t:i for i,t in enumerate(row)} for row in ms]
    for k,c in z.items():
        assert not k&255
        arr[tuple(ids[i][k>>(8*(i+1))&255] for i in range(3))]+=c
    for mm,rows in zip(ms,missing):
        A=fmpq_mat([[a.get(k,0) for k in mm] for a in rows]);T=null(A)
        Z=np.array([[int(T[i,j].p)*2520//int(T[i,j].q) for i in range(T.nrows())] for j in range(T.ncols())],np.int64)
        # Clear per-row factors before contractions.
        for x in Z:x//=np.gcd.reduce(x)
        arr=np.moveaxis(np.tensordot(Z,arr,axes=(1,0)),0,-1)
    return arr.ravel()
def run():
    sc=seeds();even=[plus(x,swap(x)) for x in sc]
    _,rk=gram(even).rref();assert rk==6
    independent=[]
    for x in even:
        if gram(independent+[x]).rank()>len(independent):independent.append(x)
    z=independent;g=gram(z);h=gram([project_low(act(x,0,True)) for x in z]);cy=null(h)
    assert cy.ncols()==3
    arr=[]
    for col in z:
        v=col
        for o in range(8):v=act(v,o,False)
        arr.append(bottom(v))
    a=np.column_stack(arr);bb=fmpq_mat(np.unique(a,axis=0).tolist());D=null(bb)
    assert D.ncols()==5
    pair=D.transpose()*g*cy
    assert pair.rank()==2
    rows=[]
    for i in range(pair.nrows()):
        r=pair.tolist()[i]
        if fmpq_mat(rows+[r]).rank()>len(rows):rows.append(r)
    ids=[];cur=[]
    for j,row in enumerate(pair.tolist()):
        if fmpq_mat(cur+[row]).rank()>len(cur):ids.append(j);cur.append(row)
    witness=[[str(D[i,j]) for i in range(D.nrows())] for j in ids]
    return dict(seeds='1+graded high-exchange, in order from seeds(), retaining first independent columns',
          independent_seed_indices=[i for i,x in enumerate(even) if any(x is y for y in z)],
          positive_gram=str(g),dual_high_even=witness,joint_columns=[[str(v) for v in y] for y in cy.transpose().tolist()],
          pairing=[[str(x) for x in r] for r in cur])
if __name__=='__main__':print(json.dumps(run(),indent=2))

