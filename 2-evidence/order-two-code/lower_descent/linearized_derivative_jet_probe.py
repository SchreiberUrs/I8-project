"""Calibrate QW from the linearized curvature Bianchi and Q^2 rho.

The probe uses exact on-shell plane-wave gravitino jets. It is a convention
check and a starting point for the 652-dimensional derivative completion,
not a full unisolvent tensor certificate for that complex.
"""
import cubic_descent_engine as c
from check_generator_gradient_defect import H12s
from fractions import Fraction as F
import numpy as np,json,time
e=c.e;root=c.root

def wave_gravitino(seed):
    k=np.array([1,1]+[0]*9,dtype=np.int64)
    slash=e.G[0]-e.G[1]
    rows=[]
    for a in range(9):
        block=np.zeros((32,288),dtype=np.int64);block[:,32*a:32*(a+1)]=slash;rows.extend(block)
    rows.extend(np.concatenate([int(e.eta[a])*e.G[a] for a in range(2,11)],axis=1))
    ns=e.nullspace(rows,288);assert len(ns)==128
    rnd=np.random.default_rng(seed).integers(-1,2,128)
    val=np.zeros(288,dtype=object)
    for coeff,row in zip(rnd,ns):
        for j,z in row.items():val[j]+=int(coeff)*z
    assert all(F(v).denominator==1 for v in val)
    psi=np.zeros((11,32),dtype=np.int64);psi[2:]=np.array(val,dtype=np.int64).reshape(9,32)
    rho=k[:,None,None]*psi[None,:,:]-k[None,:,None]*psi[:,None,:]
    assert not np.any(e.T@np.array([rho[a,b] for a,b in e.pairs]).reshape(-1))
    return k[:,None,None,None]*rho[None,:,:,:]

def curvature_variation(T):
    row=c.gamma_row(1)
    # A[derivative, gamma-index, rho-index, rho-index].
    A=np.einsum('ej,acdj->aecd',row,T,optimize=True)
    R=A-A.transpose(0,3,1,2)+A.transpose(0,3,2,1)
    W=R-R.swapaxes(0,1)
    return W

def main():
    start=time.time();H=H12s();results=[]
    for seed in (16000,16001):
        T=wave_gravitino(seed);W=curvature_variation(T)
        assert np.array_equal(W,W.transpose(2,3,0,1))
        assert not np.any(W-W.transpose(0,2,1,3)+W.transpose(0,2,3,1))
        assert not np.any(np.einsum('abad,a->bd',W,e.eta))
        A=6*np.einsum('abij,j->abi',c.Wmat(W),e.s)
        DF=np.array([e.Q@np.array([T[d,a,b] for a,b in e.pairs]).reshape(-1) for d in range(11)])
        B=np.einsum('aj,bjk->abk',DF,H,optimize=True);B=-B+B.swapaxes(0,1)
        nz=np.flatnonzero(A);assert len(nz)
        factor=-F(int(B.flat[nz[0]]),int(A.flat[nz[0]]))
        assert np.array_equal(A.astype(object)*factor+B.astype(object),np.zeros(A.shape,dtype=object))
        import g04_rho2w_basis as gb
        item={'family':[2,1,1],'blocks':['ab','c','ad','e','bf','cf','de']}
        RR=np.array([[c.fermion(seed+2),c.fermion(seed+3)]]);gb.M.clear()
        defect=int(gb.evaluate(item,RR,W[None])[0])
        results.append({'seed':seed,'QW_factor':str(factor),'Q_squared_rho_on_cone':True,
                        'nonzero_entries':len(nz),'QJ_rho2_Drho_sector':defect})
    report={'status':'PASS','tests':results,'R11_formula':'R_s,e;cd=M_e,cd-M_c,de+M_d,ce',
            'QW_formula':'factor*(partial_a R_s,b;cd-partial_b R_s,a;cd)',
            'scope':'Exact plane-wave convention checks; not a universal derivative-complex certificate.','seconds':time.time()-start}
    (root/'linearized_derivative_jet_probe.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(report,flush=True)
if __name__=='__main__':main()
