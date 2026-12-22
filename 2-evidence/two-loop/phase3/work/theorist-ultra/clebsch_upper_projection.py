"""Carry a new eight-neutral binary row to the 419 plus eleven released reduced upper constraints."""
import numpy as np
from fractions import Fraction as Q
from hashlib import sha256
from neutral_merged_symbol import hc,gz,cov
from neutral_pair_projection import pf

def pivots(A,p,aug=None):
    A=np.array(A%p,dtype=np.int64);h,w=A.shape
    if aug is not None:A=np.column_stack((A,np.asarray(aug)%p))
    piv=[];r=0
    for j in range(w):
        hit=np.flatnonzero(A[r:,j])
        if not len(hit):continue
        i=r+hit[0];A[[i,r]]=A[[r,i]];A[r]=(A[r]*pow(int(A[r,j]),-1,p))%p
        v=A[:,j].copy();v[r]=0;A=(A-v[:,None]*A[r])%p
        piv.append(j);r+=1
        if r==h:break
    return piv,A
def inverse(A,p):
    ix,R=pivots(A,p,np.eye(len(A),dtype=np.int64));assert len(ix)==len(A)
    return R[:,len(A):]
def matrix(A,p):
    return np.array([[pf(v,p) for v in row] for row in A],dtype=np.int64)
def kernel(p):
    dc=hc.archive(hc.FIX,"gram-affine-matrix-cert.json");K=np.zeros((787,364),np.int64)
    for i,(idx,(den,terms)) in enumerate(zip(dc["rem"],dc["rhs"])):
        K[idx,i]=int(den)%p
        for k,t in terms:K[dc["cols"][k],i]=-int(t)%p
    return K
class Projection:
    def __init__(self,p):
        self.p=p;self.K=kernel(p);loc=gz("local-data");G=self.G=np.array(loc["binary"],np.int64)%p
        self.GK=G@self.K%p;self.ix=pivots(self.GK,p)[0];assert len(self.ix)==262
        self.inv=inverse(self.GK[:,self.ix],p)
        B=gz("morning-fixed-matrix");self.B=np.array([[int(x)%p for x in r] for r in B["n"]],np.int64)
        L=np.array([[int(x)%p for x in r["coeff"]] for r in gz("morning-affine-tests")["rows"]],np.int64)
        assert not np.any(L@self.B%p) and len(pivots(self.B,p)[0])==220
        data=hc.archive(hc.DUAL,"d2-section-columns.json")
        self.ys=matrix(data["local_scalar_lifts"],p);U=matrix(data["primitive_constraint_columns"],p)
        ii=pivots(L,p)[0];self.u0=np.zeros((262,11),np.int64);self.u0[ii]=inverse(L[:,ii],p)@U%p
        assert np.array_equal(L@self.u0%p,U)
    def project(self,A):
        p=self.p; A=np.asarray(A,dtype=np.int64)%p; AK=A@self.K%p
        r=AK[:,self.ix]@self.inv%p
        assert np.array_equal(r@self.GK%p,AK)
        # Only the 11 classes modulo the 419-image are specified by the integer public certificate.
        return r@self.B%p,((A-r@self.G%p)@self.ys+r@self.u0)%p

def main():
    for path,pin in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==pin
    A=np.load(hc.HERE/'clebsch-four-mode-symbol.npz')['binary'].reshape(81,-1)
    for p in (1009,1013):
        proj=Projection(p);b,u=proj.project(A)
        star=np.array([pf(x,p) for x in gz("local-data")["particular"]],np.int64);pos=A@star%p
        print(p,"all Fourier margins (raw, 419, 430, with P)",[cov.rank(x,p) for x in (A,b,np.column_stack((b,u)),np.column_stack((b,u,pos)))],flush=True)
        i=5*9+6; print("three-reading 419 first nonzero",next(((j,int(v)) for j,v in enumerate(b[i]) if v),None),"neglecting its column normalization",flush=True)
if __name__=="__main__":main()

