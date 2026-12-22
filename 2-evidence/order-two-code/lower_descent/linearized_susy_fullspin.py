"""Full-spinor polynomial checks of the linearized on-shell differential.

Unlike cone-point probes, these compare every symmetric spinor coefficient.
Equivariance and irreducibility promote one nonzero admissible jet in each
input module to a universal linear identity (Schur-kernel argument).
"""
import cubic_descent_engine as c
from check_generator_gradient_defect import gradient
from linearized_derivative_jet_probe import wave_gravitino
from fractions import Fraction as Fr
import numpy as np,json,time
e=c.e;root=c.root
CG1=np.array([e.CC@g for g in e.G]);V=CG1*e.eta[:,None,None]
CG2={(a,b):e.CC@e.gm((a,b)) for a,b in e.pairs}

def H12():
    H=np.zeros((11,330,32,32),dtype=np.int64)
    for a in range(11):
        for j,inds in enumerate(e.fours):
            if a in inds:
                rem=tuple(v for v in inds if v!=a)
                H[a,j]=2*e.sign((a,)+rem)*int(np.prod(e.eta[list(rem)]))*e.gm(rem)
            else:H[a,j]=-int(np.prod(e.eta[list(inds)]))*e.gm((a,)+inds)
    return H

def qF_coeff(R):
    """Q_s F_I = returned[I,alpha] s^alpha, R a two-form spinor."""
    out=[]
    for a,b,c_,d in e.fours:
        row=np.zeros(32,dtype=np.int64)
        for i,k,l,m,sg in [(a,b,c_,d,1),(a,c_,b,d,-1),(a,d,b,c_,1),(b,c_,a,d,1),(b,d,a,c_,-1),(c_,d,a,b,1)]:
            row+=2*sg*(CG2[i,k]@R[l,m])
        out.append(row)
    return np.array(out)

def qF_matrix(D):
    """If delta rho_ab=D_ab*s, return the unsymmetrized Q_s deltaF matrix."""
    out=[]
    for a,b,c_,d in e.fours:
        row=np.zeros((32,32),dtype=np.int64)
        for i,k,l,m,sg in [(a,b,c_,d,1),(a,c_,b,d,-1),(a,d,b,c_,1),(b,c_,a,d,1),(b,d,a,c_,-1),(c_,d,a,b,1)]:
            row+=2*sg*(CG2[i,k]@D[l,m])
        out.append(row)
    return np.array(out)

def qW_coeff(T):
    """Q_s W_abcd = returned[alpha,a,b,c,d] s^alpha."""
    A=np.einsum('eij,acdj->iaecd',CG1,T,optimize=True)
    R=A-A.transpose(0,1,4,2,3)+A.transpose(0,1,4,3,2)
    return R-R.swapaxes(1,2)

def qW_matrix(T):
    """T[d,a,b,j,l] is delta(partial_d rho_ab)^j, linear in s^l."""
    A=np.einsum('eij,acdjl->iaecdl',CG1,T,optimize=True)
    R=A-A.transpose(0,1,4,2,3,5)+A.transpose(0,1,4,3,2,5)
    return R-R.swapaxes(1,2)

def wave_weyl():
    k=np.array([1,1]+[0]*9,dtype=np.int64)
    h=np.zeros((11,11),dtype=np.int64);h[2,3]=h[3,2]=1
    W=np.einsum('a,c,bd->abcd',k,k,h)-np.einsum('b,c,ad->abcd',k,k,h)
    W-=np.einsum('a,d,bc->abcd',k,k,h);W+=np.einsum('b,d,ac->abcd',k,k,h)
    assert not np.any(np.einsum('abad,a->bd',W,e.eta))
    return k,W

def proportional(A,B):
    nz=np.flatnonzero(B);assert len(nz)
    ratio=Fr(int(A.flat[nz[0]]),int(B.flat[nz[0]]))
    assert np.array_equal(A.astype(object)*ratio.denominator,B.astype(object)*ratio.numerator)
    return ratio

def main():
    start=time.time();H=H12();DF=gradient(24000);W=c.weyl(24001);T=wave_gravitino(24002)
    assert np.any(DF) and np.any(W) and np.any(T)
    D=np.einsum('aj,bjkl->abkl',DF,H,optimize=True);D=-D+D.swapaxes(0,1)
    A=qF_matrix(D);A=A+A.swapaxes(-1,-2)
    expect=2*np.einsum('dij,dn->nij',V,DF,optimize=True)
    factorF=proportional(A,expect)
    # The W part of Q^2 F must vanish identically, off the cone.
    AW=qF_matrix(c.Wmat(W));assert not np.any(AW+AW.swapaxes(-1,-2))
    QW=qW_coeff(T)
    assert np.array_equal(QW,QW.transpose(0,3,4,1,2))
    assert not np.any(QW-QW.transpose(0,1,3,2,4)+QW.transpose(0,1,3,4,2))
    assert not np.any(np.einsum('iabad,a->ibd',QW,e.eta))
    N=6*np.array([c.Wmat(w) for w in QW])
    QDF=np.array([qF_coeff(t) for t in T])
    BB=np.einsum('aji,bjkl->iabkl',QDF,H,optimize=True)
    N+=-BB+BB.swapaxes(1,2)
    sym=N+N.swapaxes(0,4)
    rhs=2*np.einsum('dij,dabk->iabkj',V,T,optimize=True)
    factorR=proportional(sym,rhs)
    assert factorF==factorR
    # Remaining field W: independent irreducible DW and D2F sectors.
    k,WW=wave_weyl();DT=k[:,None,None,None,None]*c.Wmat(WW)[None]
    QQW=qW_matrix(DT);QQW+=QQW.swapaxes(0,5).copy()
    expected=-4*np.einsum('dij,d,abce->iabcej',V,k,WW,optimize=True)
    assert np.array_equal(QQW,expected) # matrices are2Q^2W, then symmetrized
    del QQW,expected,DT
    ff=np.zeros(330,dtype=np.int64);ff[e.fours.index((0,2,3,4))]=1;ff[e.fours.index((1,2,3,4))]=1
    HF=np.einsum('j,ajkl->akl',ff,H,optimize=True)
    DR=-k[:,None,None,None]*HF[None]+k[None,:,None,None]*HF[:,None]
    DT=k[:,None,None,None,None]*DR[None]
    QQW=qW_matrix(DT);assert not np.any(QQW+QQW.swapaxes(0,5))
    report={'status':'PASS_FULL_SPINOR_COEFFICIENTS',
            'normalization':'Stored arrays compare12 Q_s^2 with translation V^a partial_a. No cone substitution is made.',
            'twelve_Q_squared_translation_factor':str(factorF),
            'Q2_F_gradient_full_spinor':True,'Q2_F_Weyl_full_spinor_zero':True,
            'QW_Weyl_symmetries_full_spinor':True,'Q2_rho_full_spinor':True,
            'Q2_W_DW_full_spinor':True,'Q2_W_D2F_full_spinor_zero':True,
            'input_modules':{'DF':3003,'W':1144,'Drho':10240,'DW':7150,'D2F':15400},
            'promotion':'Each tested difference is an equivariant linear map out of the stated irreducible input module. All spinor coefficients vanish on a nonzero vector; its invariant kernel is therefore the entire module.',
            'scope':'Linearized flat-background on-shell jets. All three field commutators are checked; nonlinear field-degree terms are not included.',
            'seconds':time.time()-start}
    (root/'linearized_susy_fullspin.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(report,flush=True)
if __name__=='__main__':main()
