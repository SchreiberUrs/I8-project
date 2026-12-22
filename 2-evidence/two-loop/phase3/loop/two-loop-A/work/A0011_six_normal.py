"""Eliminate the independent sixth normal on every full-rank five-dimensional sextic daughter.
The moving hyperplane is normalized to unit Pfaffian before its infinitesimal SL4 lift."""
from A0010_angular import J,O,pf,momentum,angular,angular_vector
from A0011_source_frame import data
from A0011_velocity_source import rays,central
from A0010_verify_matrix import W,controls
from replay_A0010 import digest
from fractions import Fraction as Q
from itertools import combinations
from flint import fmpq_mat
from pathlib import Path
import numpy as np,json
E=list(combinations(range(4),2))
class Scalars:
    @staticmethod
    def h(q):return q
    @staticmethod
    def const(q):return Q(q)
def inv(a):
    m=fmpq_mat([[str(v) for v in row] for row in a]);assert m.det()
    return np.array([[Q(str(v)) for v in r] for r in m.inv().tolist()],object)
def vector(p):return [p[i,j] for i,j in E]
def normal(ps,ds):
    A=fmpq_mat([[str(x) for x in vector(p)] for p in ps]);assert A.nrows()==6
    select,idx=A.transpose().rref();keep=[next(k for k,x in enumerate(r) if x) for r in select.tolist()[:idx]]
    if idx!=5:return None
    M=fmpq_mat([[str(x) for x in vector(ps[k])] for k in keep]+[[1,0,0,0,0,1]])
    b=fmpq_mat([[str(-2*ds[k])] for k in keep]+[[0]]);z=M.solve(b);D=np.zeros((4,4),object)
    for (i,j),q in zip(E,z.tolist()):D[i,j]=Q(str(q[0]));D[j,i]=-D[i,j]
    A=-O@D/2
    assert not np.trace(A) and np.array_equal(A.T@O+O@A,D)
    for p,d in zip(ps,ds):assert not np.any(A@p+p@A.T+d*O)
    return A
def mate(B):
    for i,j in E:
        if O[i,j]:continue
        R=np.eye(4,dtype=int).astype(object)[:,[i,j]];q=B.T@O@R
        if q[0,0]*q[1,1]!=q[1,0]*q[0,1]:return R@inv(q)
    raise ValueError('no Lagrangian complement')
def little(B,v):
    for i,j in E:
        a=B[[i,j]];det=a[0,0]*a[1,1]-a[1,0]*a[0,1]
        if det:
            K=inv(a)@v[[i,j]]
            assert not np.trace(K) and np.array_equal(B@K,v);return K
    raise ValueError('degenerate external plane')
def root(j,i,sc,theta):
    _,base=data(rays(),central.XI,sc,0,Q(0),Scalars)
    g=np.array([[1,0],[theta,1]],dtype=object)
    for ud in ((2,3,-1,4),(3,2,5,1),(-1,3,2,4),(1,4,-2,3)):
        v=base[j][:,0]+theta*base[j][:,1]/sc[j-3];u=angular_vector(v,ud)
        for refs in ((0,1),(1,2),(2,0)):
            try:bs,Ds=angular(base,sc[j-3],j,g,u,refs)
            except (ValueError,ZeroDivisionError):continue
            def mass(z):return pf(sum(momentum(bs[k]+Ds[k]*z) for k in (j,i)))
            a=mass(0);b=mass(1)-a
            if not a or not b:continue
            z=-a/b;B=[b+d*z for b,d in zip(bs,Ds)];assert not mass(z)
            assert all(not q[:,0]@O@q[:,1] for q in B)
            ps=[momentum(b) for b in B];assert not np.any(sum(ps))
            return B,ps
    return None
def certify(j,i,raised,sc,theta):
    f=root(j,i,sc,theta)
    if not f:return None
    B,ps=f;other=[k for k in range(7) if k not in (j,i)]
    den=sc[raised-3];ds=[-den/3]*3+[den*int(k==raised) for k in range(3,7)]
    A=normal([ps[i]+ps[j],*[ps[k] for k in other]],[ds[i]+ds[j],*[ds[k] for k in other]])
    if A is None:return None
    rec=[];left=[]
    for k,(b,p,d) in enumerate(zip(B,ps,ds)):
        D=d*mate(b)@J;assert np.array_equal(D@J@b.T+b@J@D.T,d*O)
        dp=A@p+p@A.T+d*O;eta=dp[0,1]
        assert np.array_equal(dp,eta*O)
        V=A@b+D;anti=-A.T@O.T@b-O.T@D;assert np.array_equal(anti,-O.T@V)
        if k in other:
            K=little(b,V);rec.append([k,list(map(str,K.flat))])
        else:left.append(eta)
    assert sum(left)==0
    return dict(marked=j,emitter=i,raised=raised,theta=theta,
                sl4=list(map(str,A.flat)),opposite_split_slopes=list(map(str,left)),spectator_little_rotations=rec)
def main():
    controls();out=[];sc=list(map(Q,(2,3,5,7)))
    for j in (4,5,6):
        for i in range(7):
            if j==i:continue
            v=next((v for t in (1,2,-1,3) if (v:=certify(j,i,3,sc,t))),None)
            assert v is not None,(j,i);out.append(v)
    assert any(Q(v['opposite_split_slopes'][0]) for v in out)
    return dict(rational_pair_roots=out,unit_pfaffian_first_variation=True,sha256={p.name:digest(p) for p in
           (Path(__file__),W/'A0010_angular.py',W/'A0011_source_frame.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

