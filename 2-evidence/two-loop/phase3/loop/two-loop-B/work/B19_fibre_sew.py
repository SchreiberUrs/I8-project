"""Fermion signs, proper label extraction, and a rational residual-torus sphere quadrature."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb,factorial,prod
import argparse
import numpy as np
from B18_flags import WORK,publish
from B8_nine_plane_d9 import fmpz_mat

def lagrange(n,k):
    out=[]
    for i in range(n+1):
        p=[1]
        for j in range(n+1):
            if i==j:continue
            p=[-j*x+y for x,y in zip(p+[0],[0]+p)]
        out.append(Q(p[k],(-1)**(n-i)*factorial(i)*factorial(n-i)))
    return out

def cliff(f):
    d=2**(f//2);eye=np.eye(d,dtype=object);gamma=[]
    for k in range(f//2):
        a=np.zeros((d,d),dtype=object);b=a.copy()
        for j in range(d):
            step=(-1)**(j%(1<<k)).bit_count()
            if j>>k&1:b[j^(1<<k),j]=step
            else:a[j^(1<<k),j]=step
        gamma.extend([a+b,a-b])
    g=[eye]
    for a in gamma:g+= [v@a for v in g]
    assert all(np.array_equal(u@v,-v@u) for i,u in enumerate(gamma) for v in gamma[i+1:])
    return g

def parity(parts):
    return (-1)**sum((s&i-1).bit_count() for j,m in enumerate(parts) for k in range(m.bit_length())
                      if m&(i:=1<<k) for s in parts[j+1:])
def test(m,f,r):
    b=m-f;odd=(1<<f)-1;cl=cliff(f);d=len(cl[0]);I=np.eye(2,dtype=object);O=I*0
    def tensor(j,mask,e):
        return np.array([[((j+3)*17+(mask+5)*(j+1+3*a+5*k)+a*k+11*e*(mask+5*a+1))%19-8
                          for k in range(2)] for a in range(2)],dtype=object)
    matrices=[[[tensor(j,i,e) for e in range(2)] for i in range(1<<m)] for j in range(5)]
    direct=O.copy();first=0
    for pick in product(range(5),repeat=m):
        p=[0]*5
        for i,j in enumerate(pick):p[j]|=1<<i
        sign=parity([x&odd for x in p]);first+=sign<0
        C=[I.copy()]+[O.copy() for _ in range(r)]
        for q,j in enumerate(p):
            a,c=matrices[q][j];C=[v@a+(C[e-1]@c if e else O) for e,v in enumerate(C)]
        direct+=sign*C[r]
    nodes=lagrange(5*m,m);zs=lagrange(5,r);out=O.copy();dim=2*d
    F=lambda v:fmpz_mat(v.tolist());J=fmpz_mat(np.eye(dim,dtype=np.int64).tolist());zero=J*0
    # Top Clifford coefficient of a split matrix is tr(g_top^{-1} M)/d.
    dual=np.kron(cl[-1].T,I)
    for sa in range(1<<max(0,b-1)):
        positions=[1 if i==b-1 or not(sa>>i&1) else -1 for i in range(b)]
        wsign=prod(positions)
        M=[[[zero for _ in range(2)] for a in range(m+1)] for j in range(5)]
        for j in range(5):
            for mask in range(1<<m):
                sgn=prod(v for i,v in enumerate(positions) if mask>>(f+i)&1)
                for e in range(2):
                    M[j][mask.bit_count()][e]+=F(sgn*np.kron(cl[mask&odd],matrices[j][mask][e]))
        for z,wz in enumerate(zs):
            if not wz:continue
            args=[[a+z*c for a,c in row] for row in M]
            for t,wt in enumerate(nodes):
                if not wt:continue
                result=J
                for q in args:
                    value=zero
                    for y in reversed(q):value=t*value+y
                    result=result*value
                y=dual@np.array([int(x) for x in result.entries()],dtype=object).reshape(dim,dim)
                top=sum((y[2*i:2*i+2,2*i:2*i+2] for i in range(d)),O.copy())
                out+=top*(wsign*wt*wz/d/(2**max(0,b-1)))
    assert np.array_equal(out,direct) and any(direct.flat) and (not f or first)
    return dict(labels=m,fermions=f,radial_coefficient=r,signed_direct_members=first,
                labelled_assignments=5**m,clifford_dimension=d,coefficient=direct.tolist())

def weight_nodes(F,t):
    # On the sphere the first Witt-pair product follows from its norm.
    if not t:return comb(F+11,11)
    lin=11-2*t;quad=t-1
    if not quad:return comb(F+lin,lin)
    return sum(comb(j+quad-1,quad-1)*comb(F-2*j+lin,lin) for j in range(F//2+1))
def sphere(squared_pairs,linear_axes):
    # Paired equivariant coordinates are e_i.f_i on the unit sphere.
    # For a power of a Witt pair there are a! cross Wick contractions.
    if any(z%2 for z in linear_axes):return Q()
    a=sum(squared_pairs)+sum(linear_axes)//2
    return Q(prod(factorial(k) for k in squared_pairs)*prod(prod(range(1,v,2)) for v in linear_axes),
             prod(11+2*i for i in range(a)))
def quadrature():
    # Eliminate b0=(1-sum_j y_j^2-2*b1)/2; use rational moments on the remaining variables.
    # These seven axes are an orthogonal continuation of the complement of two Witt pairs.
    from collections import defaultdict
    terms=0
    for a in range(6):
        for b in range(5):
            for m in range(4):
                for n in range(4):
                    seed={(b,(2*m,n,0,0,0,0,0)):Q(1)}
                    for _ in range(a):
                        d=defaultdict(Q)
                        for (j,v),c in seed.items():
                            d[j,v]+=c/2;d[j+1,v]-=c
                            for i in range(7):
                                x=list(v);x[i]+=2;d[j,tuple(x)]-=c/2
                        seed=d
                    val=sum(c*sphere((j,),v) for (j,v),c in seed.items())
                    assert val==sphere((a,b),(2*m,n,0,0,0,0,0))
                    terms+=1
    return terms
def main():
    return dict(clifford_sign_checks=[test(5,2,3),test(5,4,2),test(4,0,2)],
                rational_sphere_identities=quadrature(),
                sphere_node_counts={m:{t:weight_nodes(30+4*m,t) for t in (0,1,2)} for m in range(5,11)})
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');v=ap.parse_args()
    z=main();publish('B19-fibre-sew.json',z,v.verify);print(z['clifford_sign_checks'],z['rational_sphere_identities'],z['sphere_node_counts'][9])
