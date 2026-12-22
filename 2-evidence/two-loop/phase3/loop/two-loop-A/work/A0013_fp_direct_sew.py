"""Direct 32-component rational replay of the two-path integrand.
Use a null but nonzero bare form momentum to remove the pinched term without
using an exterior-grade projector. Enumerate the ordered paths explicitly.
"""
from fractions import Fraction as Q
from itertools import permutations,combinations
from math import factorial
from pathlib import Path
from time import perf_counter
from hashlib import sha256
import json
import physical_gravitino_cut
from flint import fmpq_mat,fmpq
from A0013_fp_double_path import all_paths,sewvec,bitset,weights,controls
from A0013_fp_form_endpoints import free,fm,M3,exterior,vec,inner
from A0012_unmarked_sunset import slash
def dense(A):return fmpq_mat(A.toarray().tolist())
def zero():return fmpq_mat(32,32)
def dot(a,b):return Q(inner(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def e(i,v=1):return tuple(v*int(i==j) for j in range(11))
basis=[add(e(i,2),e(5+i)) for i in range(3)]
axis=e(10);J=dense(slash(axis))
for b in basis:J=J*dense(slash(b))
J=J/8
assert J*J==fmpq_mat(32,32,[int(i==j) for i in range(32) for j in range(32)])
def matrix_series(q,w,inds,cap,orientation):
    q0=dense(slash(q))*orientation;v0=J*q0;v1=J*dense(slash(axis))*orientation
    mass=int(dot(q,q));tangent=int(dot(q,axis));assert mass
    A=[q0/mass]+[zero() for _ in range(cap)]
    for order in inds:
        total=0;current=A
        for label in order:
            total+=w[label];out=[]
            for j in range(cap+1):
                B=current[j]*v0
                if j:B+=total*current[j-1]*v1-2*total*tangent*out[j-1]
                if j>=2:B-=total**2*out[j-2]
                out.append(B/mass)
            current=out
        yield current

def direct_kernel(r):
    C=free()[0].tocsc();F=[fm(exterior(vec(r),{m:1})) for m in M3];pairs=[]
    for i,X in enumerate(F):
        j=int(C.indices[C.indptr[i]]);v=int(C.data[C.indptr[i]])
        if X.nnz and F[j].nnz:pairs.append((dense(X),v*dense(F[j])))
    def apply(A):
        Z=zero()
        for left,right in pairs:Z+=left*A*right
        return Z
    return apply

def eval_at(poly,p):
    return sum((int(v)*prod_q(p,e) for e,v in poly.terms()),Q())
def prod_q(p,e):
    z=Q(1)
    for v,d in zip(p,e):
        if d:z*=v**int(d)
    return z
def source_point(k,l):
    def split(q):
        x=dot(q,axis);b=sum((dot(q,t)**2/4 for t in basis),Q());o=dot(q,q)-x*x-b
        return x,b,o
    a,b,c=split(k),split(l),split(add(k,l))
    return (a[0],b[0],a[1],b[1],c[1],a[2],b[2],c[2],1/dot(k,k),1/dot(l,l))
def number(q):return Q(int(q.p),int(q.q))
def run(n,s,cap,k,r,all_orders):
    controls();l=neg(add(r,k));assert not inner(r,r)
    w=weights(n);p=source_point(k,l);do=direct_kernel(r)
    data,ordered=all_paths(w,cap,max(s,n-s) if all_orders else 0)
    left_seq=combinations(range(n),s) if all_orders else [tuple(range(s))]
    out=[Q() for _ in range(cap+1)];count=0
    for first in left_seq:
        other=tuple(j for j in range(n) if j not in first)
        A=[zero() for _ in range(cap+1)];B=[zero() for _ in A]
        for seq in matrix_series(k,w,permutations(first) if all_orders else [first],cap,1):
            for j,H in enumerate(seq):A[j]+=H
        for seq in matrix_series(l,w,permutations(other) if all_orders else [other],cap,-1):
            for j,H in enumerate(seq):B[j]+=H
        A=[do(H).entries() for H in A];B=[H.transpose().entries() for H in B]
        aa=data[bitset(first)] if all_orders else ordered(first)
        bb=data[bitset(other)] if all_orders else ordered(other)
        px=[eval_at(sewvec(aa,s,j,0),p) for j in range(cap+1)]
        py=[eval_at(sewvec(bb,n-s,j,1),p) for j in range(cap+1)]
        for d in range(cap+1):
            direct=sum((number(sum((v*w for v,w in zip(A[j],B[d-j]) if v and w),fmpq(0))) for j in range(d+1)),Q())
            compact=-168*32*Q((-1)**(n-s+1),4)*sum((px[j]*py[d-j] for j in range(d+1)),Q())
            assert direct==compact,(d,first,direct,compact)
            out[d]+=direct;count+=1
    assert any(out)
    return dict(n=n,split=[s,n-s],all_orders=all_orders,orders=factorial(n) if all_orders else 1,coefficients_compared=count,
        highest_degree=cap,totals=[str(v) for v in out],k=k,r=r)
def main():
    t=perf_counter()
    r=(1,1,1,0,1,-2,1,-1,0,0,2);k=(2,-1,3,1,-1,1,2,-1,2,1,1)
    r2=(1,0,1,1,0,-2,0,2,-2,1,2);k2=(1,2,-1,1,0,-2,1,1,2,-1,-1)
    rows=[run(4,2,16,k,r,True),run(6,2,6,k2,r2,False),run(10,4,10,k,r,False)]
    print(json.dumps(dict(rows=rows,seconds=perf_counter()-t,
        meaning='Actual 165-form-metric endpoint sum on 32-component oriented matrix paths. A null internal momentum kills only the pinched term algebraically. All derivative orders through sixteen at four fields, and through the required order ten for a ten-field word.'),indent=2))
if __name__=='__main__':main()
