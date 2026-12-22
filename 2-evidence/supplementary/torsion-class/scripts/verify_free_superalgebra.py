"""Full-spinor free supersymmetry closure; no pure-cone substitution.
Equivariant linear identities are checked on a nonzero vector in each
irreducible input jet module, with every symmetric spinor coefficient retained.
"""
import json,time
from fractions import Fraction
import numpy as np
import seven_quartic_probe as q
import free_tensor_fixtures as f
from quadratic_fixtures import waves
ROOT=q.ROOT
CG1=np.array([q.C@g for g in f.G]);V=CG1*q.eta[:,None,None]
CG2={(a,b):q.C@q.gm((a,b)) for a,b in q.pairs}
def hmatrix():
    H=np.zeros((11,330,32,32),dtype=np.int64)
    for a in range(11):
        for j,I in enumerate(q.fours):
            if a in I:
                rem=tuple(x for x in I if x!=a)
                H[a,j]=2*q.sign((a,)+rem)*int(np.prod(q.eta[list(rem)]))*q.gm(rem)
            else:H[a,j]=-int(np.prod(q.eta[list(I)]))*q.gm((a,)+I)
    return H
def wmat(W):
    out=np.zeros((11,11,32,32),dtype=np.int64)
    for c,d in q.pairs:out+=int(q.eta[c]*q.eta[d])*W[:,:,c,d,None,None]*q.gm((c,d))
    return out
def qf(R):
    out=[]
    for a,b,c,d in q.fours:
        row=np.zeros((32,)+R.shape[3:],dtype=np.int64)
        for i,k,l,m,z in [(a,b,c,d,1),(a,c,b,d,-1),(a,d,b,c,1),(b,c,a,d,1),(b,d,a,c,-1),(c,d,a,b,1)]:
            row+=2*z*(CG2[i,k]@R[l,m])
        out.append(row)
    return np.array(out)
def qw(T):
    A=np.einsum('eij,acdj->iaecd',CG1,T,optimize=False)
    R=A-A.transpose(0,1,4,2,3)+A.transpose(0,1,4,3,2)
    return R-R.swapaxes(1,2)
def qwmat(T):
    A=np.einsum('eij,acdjl->iaecdl',CG1,T,optimize=False)
    R=A-A.transpose(0,1,4,2,3,5)+A.transpose(0,1,4,3,2,5)
    return R-R.swapaxes(1,2)
def ratio(A,B):
    z=np.flatnonzero(B);assert len(z)
    r=Fraction(int(A.flat[z[0]]),int(B.flat[z[0]]))
    assert np.array_equal(A*r.denominator,B*r.numerator)
    return r
def main():
    start=time.time();data,info=f.fixtures(1,24101);H=hmatrix()
    DF=np.stack([data['DF'][0,:,a,b,c,d] for a,b,c,d in q.fours],axis=1)
    W=data['W'][0];T=data['Dr'][0]
    assert np.any(DF) and np.any(W) and np.any(T)
    D=np.einsum('aj,bjkl->abkl',DF,H,optimize=False);D=-D+D.swapaxes(0,1)
    A=qf(D);A=A+A.swapaxes(-1,-2)
    factorF=ratio(A,2*np.einsum('dij,dn->nij',V,DF,optimize=False))
    AW=qf(wmat(W));assert not np.any(AW+AW.swapaxes(-1,-2))
    QW=qw(T)
    for WW in QW:f.check_weyl(WW[None])
    N=6*np.array([wmat(WW) for WW in QW])
    QDF=np.array([qf(t) for t in T])
    BB=np.einsum('aji,bjkl->iabkl',QDF,H,optimize=False)
    N+=-BB+BB.swapaxes(1,2)
    rhs=2*np.einsum('dij,dabk->iabkj',V,T,optimize=False)
    factorR=ratio(N+N.swapaxes(0,4),rhs)
    assert factorF==factorR==-12
    rng=np.random.default_rng(24102)
    ks,Ws=waves(1,rng,'W');k=ks[0];WW=Ws[0]
    DT=k[:,None,None,None,None]*wmat(WW)[None]
    QQW=qwmat(DT);QQW+=QQW.swapaxes(0,5).copy()
    expected=-4*np.einsum('dij,d,abce->iabcej',V,k,WW,optimize=False)
    assert np.array_equal(QQW,expected)
    del QQW,expected,DT
    ks,Fs=waves(1,rng,'F');k=ks[0];FF=Fs[0]
    ff=np.array([FF[I] for I in q.fours],dtype=np.int64)
    HF=np.einsum('j,ajkl->akl',ff,H,optimize=False)
    DR=-k[:,None,None,None]*HF[None]+k[None,:,None,None]*HF[:,None]
    DT=k[:,None,None,None,None]*DR[None]
    QQW=qwmat(DT);assert not np.any(QQW+QQW.swapaxes(0,5))
    report={'status':'PASS_FULL_SPINOR_COEFFICIENTS','factor_12_Q_squared':str(factorF),
            'D_equals_12Q_translation_factor':-144,
            'input_modules':{'DF':3003,'W':1144,'Drho':10240,'DW':7150,'D2F':15400},
            'promotion':'All symmetric spinor coefficients checked on a nonzero admissible vector of each irreducible input module. The kernel of each equivariant linear difference is an invariant submodule.',
            'fixture':info,'seconds':time.time()-start}
    (ROOT/'certificates/free-superalgebra.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)
if __name__=='__main__':main()
