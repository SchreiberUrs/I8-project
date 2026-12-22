"""Five-dimensional angular soft deformation. Change one column of the
distinguished soft spin frame and compensate on two hard legs by shifts
parallel to its other column. Every physical channel mass is affine in z;
all angular pole positions are rational, including at finite soft scale.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import numpy as np,json
from A0006_benchmark import controls
def mat(x):return np.array([[Q(v) for v in row] for row in x],dtype=object)
J=mat([[0,1],[-1,0]])
O=mat([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])
def wedge(u,v):return np.outer(u,v)-np.outer(v,u)
def pf(x):return x[0,1]*x[2,3]-x[0,2]*x[1,3]+x[0,3]*x[1,2]
def det4(a,b,c,d):return pf(wedge(a,b)+wedge(c,d))
def momentum(b):return b@J@b.T
def four(l,t):return mat([[l[0],0],[l[1],0],[0,t[0]],[0,t[1]]])
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(k,a):return tuple(k*x for x in a)
def shell(B):
    V=[momentum(b) for b in B];assert all(not pf(v) and v[0,1]+v[2,3]==0 for v in V)
    assert not np.any(sum(V));return V
def piv(A):
    for I in combinations(range(4),3):
        m=A[list(I),:];x,y,z=m.T
        d=x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
        if d:return I,d
    raise ValueError('dependent compensator')
def solve3(A,c):
    idx,den=piv(A);out=[]
    for j in range(3):
        E=A[list(idx)].copy();E[:,j]=c[list(idx)];x,y,z=E.T
        d=x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
        out.append(d/den)
    assert np.array_equal(A@out,c);return out
def angular(B,s,j,g,u,refs=(0,1)):
    # B already includes the factor s on the second soft column in the
    # ORIGINAL four-plane frame. Perform the coherent little change before
    # reapplying this asymmetric scaling.
    base=[b.copy() for b in B]
    H=B[j].copy();H[:,1]/=s;H=H@g;v=H[:,0].copy();H[:,1]*=s;base[j]=H
    assert not v@O@u
    R=[];cc=[]
    for h in refs:
        aa,bb=B[h].T;x=v@O@aa;y=v@O@bb
        R.append(x*bb-y*aa);cc.append((x,y))
    c=solve3(np.column_stack((R[0],R[1],v)),-u)
    D=[0*b for b in B];D[j][:,1]=s*u
    for h,(x,y),k in zip(refs,cc,c[:2]):D[h]=s*k*np.outer(v,[x,y])
    return base,D
def angular_vector(v,seed):
    w=np.array([Q(x) for x in seed],object);r=v@O;i=next(i for i,a in enumerate(r) if a)
    w[i]-=r@w/r[i];return w
def fixture(scales=(2,3,5,7)):
    left=[(1,2),(4,-1),(2,1),(-1,3)]
    right=[(2,-3),(3,1),(-1,2),(1,3)]
    a=(1,0);hard=[a,a,a]
    for t,v,r in zip(scales,left,right):
        for i in (0,1):hard[i]=add(hard[i],scale(-t*r[i],v))
    B=[four(v,r) for v,r in zip(hard,[(1,0),(0,1),(-1,-1)])]
    return B+[four(l,scale(s,r)) for s,l,r in zip(scales,left,right)]
def main():
    controls();B=fixture();V=shell(B);cases=[]
    for j,s in [(3,2),(4,3),(5,5),(6,7)]:
        g=mat([[1,0],[j-2,1]]);b=B[j].copy();b[:,1]/=s
        v=(b@g)[:,0];u=angular_vector(v,[2,3,-1,4]);P,D=angular(B,Q(s),j,g,u)
        cs=[shell([p+z*d for p,d in zip(P,D)]) for z in (0,1,-2,3)]
        assert all(np.array_equal(x,y) for x,y in zip(V,cs[0]))
        nonzero=0;roots=[]
        for k in (2,3):
            for I in combinations(range(7),k):
                y=[pf(sum(c[i] for i in I)) for c in cs];a=y[1]-y[0]
                assert y[2]==y[0]-2*a and y[3]==y[0]+3*a
                if not a:continue
                z=-y[0]/a
                assert not pf(sum(momentum(P[i]+z*D[i]) for i in I))
                nonzero+=1
                if j in I and k==2:roots.append(str(z))
        cases.append(dict(leg=j,nonconstant_channels=nonzero,soft_pair_roots=roots))
    return dict(tested_channels=4*56,root_checks=cases)
if __name__=='__main__':print(json.dumps(main(),indent=2))
