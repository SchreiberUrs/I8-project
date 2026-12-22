"""Rational univariate normal geometry in the physical soft scales, with no differentiating of a Darboux basis."""
from A0011_global_normal import Q,np,O,central,rays,T,red,P,W,digest
from A0011_source_frame import complement,data
from A0010_angular import momentum,pf,solve3
from A0011_six_normal import vector,E
from A0010_verify_matrix import controls
from itertools import combinations
from flint import nmod_poly
from pathlib import Path
import json
class R:
    def __init__(self,x=0,y=1):
        if isinstance(x,R) and y==1:self.a=x.a;self.b=x.b;return
        a=x if isinstance(x,nmod_poly) else nmod_poly([red(x)],P)
        b=y if isinstance(y,nmod_poly) else nmod_poly([red(y)],P)
        if not b:raise ZeroDivisionError
        if not a:self.a=a;self.b=nmod_poly([1],P);return
        h=a.gcd(b);a=a//h;b=b//h;u=pow(int(b.leading_coefficient()),-1,P)
        self.a=a*u;self.b=b*u
    def __eq__(self,v):
        v=R(v);return self.a==v.a and self.b==v.b
    def __bool__(self):return bool(self.a)
    def __add__(self,v):
        v=R(v);return R(self.a*v.b+self.b*v.a,self.b*v.b)
    __radd__=__add__
    def __neg__(self):return R(-self.a,self.b)
    def __sub__(self,v):return self+(-R(v))
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):
        v=R(v);return R(self.a*v.a,self.b*v.b)
    __rmul__=__mul__
    def __truediv__(self,v):
        v=R(v);return R(self.a*v.b,self.b*v.a)
    def __rtruediv__(self,v):return R(v)/self
    def __pow__(self,n):return R(self.a**n,self.b**n) if n>=0 else R(self.b**(-n),self.a**(-n))
    def at(self,t):return int(self.a(t))*pow(int(self.b(t)),-1,P)%P
    def val(self):
        if not self:return 10000
        first=lambda p:next(i for i in range(len(p)) if p[i])
        return first(self.a)-first(self.b)
    def coeff(self,lo,hi):
        if not self or hi<self.val():return [0]*(hi-lo+1)
        v=self.val();a=next(k for k in range(len(self.a)) if self.a[k]);b=a-v
        den=self.b.right_shift(b);nu=self.a.right_shift(a);z=(nu*den.inverse_series_trunc(hi-v+1)).truncate(hi-v+1)
        return [int(z[i-v]) if i>=v else 0 for i in range(lo,hi+1)]
class Field:
    const=staticmethod(R);h=staticmethod(bool)
def solve(A,b):
    M=np.column_stack((A,b));m,n=A.shape;lead=[];r=0
    for j in range(n):
        h=next((k for k in range(r,m) if M[k,j]),None)
        if h is None:continue
        M[[r,h]]=M[[h,r]];u=M[r,j]
        for k in range(j,n+1):M[r,k]=R(M[r,k])/u
        for l in range(m):
            if l==r:continue
            a=M[l,j]
            if a:M[l,j:]=M[l,j:]-M[r,j:]*a
        lead.append(j);r+=1
        if r==m:break
    if any(M[k,-1] for k in range(r,m)):raise ValueError('inconsistent system')
    out=np.array([R(0)]*n,object)
    for j in range(r):out[lead[j]]=M[j,-1]
    return out
def det3(A):
    a,b,c=A;return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def kernel(B):
    for ix in combinations(range(4),3):
        A=B[list(ix)];h=np.array([(-1)**k*det3(np.delete(A,k,axis=1)) for k in range(4)],object)
        if np.any(h):assert not np.any(B@h);return h
    raise ValueError('split rank less than three')
def geo(sc,j,i,th,ud):
    t=sc[j-3];s=sc[i-3] if i>=3 else R(1)
    src,B=data(rays(),central.XI,sc,0,R(0),Field)
    D=[];ds=[-sc[0]/3]*3+[sc[0],R(0),R(0),R(0)]
    for k,b in enumerate(B):
        z=sc[k-3] if k>=3 else R(1);n=ds[k]/z
        a=complement(b[2:,1]/z,Field);c=complement(b[:2,0],Field)
        D.append(np.column_stack(([0,0,-n*a[0],-n*a[1]],[z*n*c[0],z*n*c[1],0,0])).astype(object))
    v,w=(src[j-3]@np.array([[1,0],[th,1]],object)).T
    u=np.array([R(x) for x in ud],object);p=v@O;h=next(k for k,a in enumerate(p) if a);u[h]-=(p@u)/p[h]
    for refs in ((0,1),(1,2),(2,0)):
        vec=[];ss=[]
        for k in refs:
            a,b=B[k].T;x,y=v@O@a,v@O@b;vec.append(b*x-a*y);ss.append((x,y))
        try:cs=solve3(np.column_stack((*vec,v)),-u)
        except ValueError:continue
        break
    else:raise ValueError('compensator')
    I=np.eye(4,dtype=int).astype(object);Bs=[b.copy() for b in B];Bs[j]=np.column_stack((v,w*t))
    D0=[0*b for b in B];D0[j][:,1]=u*t
    for k,c in zip(refs,cs):D0[k]=np.outer(v,v@O@B[k])*(t*c)
    def mass(z):return pf(momentum(Bs[i]+D0[i]*z)+momentum(Bs[j]+D0[j]*z))
    m0=mass(R(0));z=-m0/(mass(R(1))-m0);B=[b+d*z for b,d in zip(Bs,D0)]
    for k,c in zip(refs,cs):D[k]=(I+np.outer(v,v@O)*(t*c*z))@D[k]
    hs=[k for k in range(7) if k not in (j,i)];ps=[momentum(b) for b in B]
    assert not np.any(sum(ps)) and not mass(z)
    A=np.array([vector(p) for p in [ps[i]+ps[j],*[ps[k] for k in hs]]]+[[1,0,0,0,0,1]],object)
    dc=solve(A,np.array([-2*x for x in [ds[i]+ds[j],*[ds[k] for k in hs]]]+[0],object))
    n=0*I
    for (a,b),v0 in zip(E,dc):n[a,b]=v0;n[b,a]=-v0
    DA=-O@n/2;D=[d+DA@b for b,d in zip(B,D)]
    M=np.zeros((14,14),object)
    for k in hs:
        K=solve(B[k],-D[k][:,0]);H=solve(B[k],-D[k][:,1])
        M[2*k:2*k+2,2*k:2*k+2]=np.column_stack((K,H))
    ix=[2*k+a for k in (j,i) for a in (0,1)];BP=np.column_stack((B[j],B[i]));DP=np.column_stack((D[j],D[i]))
    h=kernel(BP);JJ=T.little(2);Z=np.eye(4,dtype=int).astype(object);mats=[]
    for a in range(4):
        for b in range(a,4):
            S=np.outer(Z[:,a],Z[:,b]);S=S if a==b else S+S.T;mats.append(S@JJ)
    LHS=[BP@m for m in mats]+[np.outer(a,h@JJ) for a in Z]
    vals=solve(np.stack([a.reshape(-1) for a in LHS],axis=1),-DP.reshape(-1));km=sum((m*c for m,c in zip(mats,vals)),np.zeros((4,4),object))
    M[np.ix_(ix,ix)]=km
    assert not np.any(M.T@T.little(7)+T.little(7)@M)
    return M,z
def main():
    controls();sc=[R(nmod_poly([0,q],P)) for q in (2,3,5,7)];j,i,th=6,0,1;d=(2,3,-1,4)
    M,z=geo(sc,j,i,th,d);from A0011_global_normal import matrices
    vals=[]
    for s0 in (1,2,-1):
        L,h,X,mm,cf,dcf=matrices(j,i,[Q(s0*k) for k in (2,3,5,7)],th,d);assert not dcf
        m0=np.zeros((14,14),np.int64);q=np.array([[R(a).at(s0) for a in r] for r in M],np.int64)
        for a,b,v in mm:m0[a,b]=v
        X=np.vectorize(red,otypes=[np.int64])(X);h=np.array(list(map(red,h)),np.int64);u=int(np.flatnonzero(h)[0])
        D=(q-m0)%P;w=(D@np.column_stack((h,X)))%P
        assert not np.any((w*h[u]-h[:,None]*w[u])%P),(s0,w)
        vals.append(dict(scale=s0,root=z.at(s0)))
    return dict(finite_matches=vals,entry_minimal_valuation=min(R(v).val() for v in M.flat),
      nonzero_generators=sum(bool(v) for v in M.flat),sha256={p.name:digest(p) for p in (Path(__file__),W/'A0011-global-normal.json',W/'A0011-normal-root-map.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
