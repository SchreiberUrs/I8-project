"""Exact free classical tensor jets and spinorial variations for rank witnesses."""
from pathlib import Path
from itertools import combinations,permutations
from fractions import Fraction
from math import lcm
import numpy as np,json,hashlib
import seven_quartic_probe as q
ROOT=q.ROOT;REF=q.REF;eta=q.eta;G=[q.gm((a,)) for a in range(11)]
CG1=np.array([q.s@q.C@g for g in G]);CG2={(a,b):q.s@q.C@q.gm((a,b)) for a,b in q.pairs}

def mapping(meta,key,rows,n,rng):
    d=meta[key]
    rr=[d[str(j)] for j in range(rows)] if isinstance(d,dict) else d
    dim=1+max(int(k) for row in rr for k in row)
    den=lcm(*(Fraction(v).denominator for row in rr for v in row.values()))
    coeff=rng.integers(-1,2,(n,dim));out=np.zeros((n,rows),dtype=np.int64)
    for j,row in enumerate(rr):
        for k,v in row.items():out[:,j]+=int(Fraction(v)*den)*coeff[:,int(k)]
    return out

def rho_from_flat(flat):
    out=np.zeros((len(flat),11,11,32),dtype=np.int64)
    for j,(a,b) in enumerate(q.pairs):out[:,a,b]=flat[:,32*j:32*(j+1)];out[:,b,a]=-out[:,a,b]
    return out

def qflux(rho):
    out=np.zeros((len(rho),330),dtype=np.int64)
    for j,(a,b,c,d) in enumerate(q.fours):
        for i,k,l,m,z in [(a,b,c,d,1),(a,c,b,d,-1),(a,d,b,c,1),(b,c,a,d,1),(b,d,a,c,-1),(c,d,a,b,1)]:
            out[:,j]+=2*z*(rho[:,l,m]@CG2[i,k])
    return q.flux(out)

def qflux_derivative(T):
    n=len(T);tmp=qflux(T.reshape(n*11,11,11,32))
    return tmp.reshape(n,11,11,11,11,11)

def H12():
    H=np.zeros((11,330,32),dtype=np.int64)
    for a in range(11):
        for j,I in enumerate(q.fours):
            if a in I:
                rem=tuple(x for x in I if x!=a)
                H[a,j]=2*q.sign((a,)+rem)*int(np.prod(eta[list(rem)]))*(q.gm(rem)@q.s)
            else:H[a,j]=-int(np.prod(eta[list(I)]))*(q.gm((a,)+I)@q.s)
    return H
H=H12()

def wrho(W):
    out=np.zeros((len(W),11,11,32),dtype=np.int64)
    for c,d in q.pairs:out+=int(eta[c]*eta[d])*W[:,:,:,c,d,None]*(q.gm((c,d))@q.s)
    return out

def gradient_rho(DF):
    flat=np.stack([DF[:,: ,a,b,c,d] for a,b,c,d in q.fours],axis=2)
    out=np.einsum('Zaj,bjk->Zabk',flat,H,optimize=False)
    return -out+out.swapaxes(1,2)

def qweyl(T):
    A=np.einsum('ej,Zacdj->Zaecd',CG1,T,optimize=False)
    R=A-A.transpose(0,1,4,2,3)+A.transpose(0,1,4,3,2)
    return R-R.swapaxes(1,2)

def check_rho(R):
    assert np.array_equal(R,-R.swapaxes(1,2))
    assert not np.any(sum(int(eta[b])*np.einsum('ij,Zaj->Zai',G[b],R[:,:,b],optimize=False) for b in range(11)))

def check_weyl(W):
    assert np.array_equal(W,-W.swapaxes(1,2)) and np.array_equal(W,-W.swapaxes(3,4))
    assert np.array_equal(W,W.transpose(0,3,4,1,2))
    assert not np.any(W-W.transpose(0,1,3,2,4)+W.transpose(0,1,3,4,2))
    assert not np.any(np.einsum('Zabad,a->Zbd',W,eta,optimize=False))

def plane_drho(n,rng):
    out=[];momenta=[]
    slash=G[0]-G[1]
    for z in range(n):
        k=np.zeros(11,dtype=np.int64);k[0]=k[1]=1
        phi=np.array([slash@rng.integers(-1,2,32) for _ in range(9)])
        trace=sum(int(eta[i])*G[i]@phi[i-2] for i in range(2,11))
        psi=np.zeros((11,32),dtype=np.int64)
        for i in range(2,11):psi[i]=9*phi[i-2]-G[i]@trace
        for step in range(2):
            pos=rng.choice([0,2,4,6,8,10],2,replace=False);neg=int(rng.choice([1,3,5,7,9]))
            v=np.zeros(11,dtype=np.int64);v[pos]=1;v[neg]=int(rng.choice([-1,1]))
            w=np.zeros(11,dtype=np.int64);w[0]=1
            L=(np.eye(11,dtype=np.int64)-2*np.outer(v,eta*v))@(np.eye(11,dtype=np.int64)-2*np.outer(w,eta*w))
            S=sum(int(v[i])*G[i] for i in range(11))@G[0]
            Lcov=eta[:,None]*L*eta[None,:]
            k=Lcov@k;psi=Lcov@psi@S.T
        assert int(k@np.diag(eta)@k)==0
        sl=sum(int(eta[i]*k[i])*G[i] for i in range(11))
        assert not np.any(psi@sl.T)
        assert not np.any(sum(int(eta[i])*G[i]@psi[i] for i in range(11)))
        rho=k[:,None,None]*psi[None,:,:]-k[None,:,None]*psi[:,None,:]
        check_rho(rho[None])
        out.append(k[:,None,None,None]*rho[None]);momenta.append(k.tolist())
    return np.array(out),momenta

def fixtures(n=40,seed=185071):
    rng=np.random.default_rng(seed)
    files={name:REF/name for name in ['full_cubic_input.json','full_weyl_input.json','full_gradient_input.json']}
    meta={name:json.loads(p.read_text()) for name,p in files.items()}
    F=q.flux(rng.integers(-1,2,(n,330)))
    RR=[rho_from_flat(mapping(meta['full_cubic_input.json'],'rho_substitution',1760,n,rng)) for _ in range(3)]
    for R in RR:check_rho(R)
    wdata=meta['full_weyl_input.json'];vals=mapping(wdata,'Weyl_substitution',1540,n,rng)
    W=np.zeros((n,11,11,11,11),dtype=np.int64)
    for j,(p,r) in enumerate(wdata['Riemann_pair_coordinates']):
        a,b=q.pairs[p];c,d=q.pairs[r]
        for aa,bb,s in [(a,b,1),(b,a,-1)]:
            for cc,dd,t in [(c,d,1),(d,c,-1)]:W[:,aa,bb,cc,dd]=s*t*vals[:,j];W[:,cc,dd,aa,bb]=s*t*vals[:,j]
    check_weyl(W)
    df=mapping(meta['full_gradient_input.json'],'gradient_substitution',3630,n,rng).reshape(n,11,330)
    DF=q.flux(df.reshape(n*11,330)).reshape(n,11,11,11,11,11)
    assert not np.any(np.einsum('Zaabcd,a->Zbcd',DF,eta,optimize=False))
    for I in combinations(range(11),5):
        assert not np.any(sum((-1)**j*DF[(slice(None),I[j])+I[:j]+I[j+1:]] for j in range(5)))
    Dr,momenta=plane_drho(n,rng)
    QW=qweyl(Dr);QDF=qflux_derivative(Dr);check_weyl(QW)
    DWr=6*wrho(W);DFr=gradient_rho(DF)
    check_rho(DWr);check_rho(DFr)
    # 12 Q^2 rho on a pure spinor, with no momentum inverses.
    assert not np.any(6*wrho(QW)+gradient_rho(QDF))
    assert not np.any(qflux(DWr)) and not np.any(qflux(DFr))
    info={'n':n,'seed':seed,'momenta':momenta,'input_hashes':{name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in files.items()},
          'checks':'All gamma traces and Weyl symmetries; pure-spinor Q^2 F and Q^2 rho with relative units.'}
    data={'F':F,'W':W,'DF':DF,'r':RR[0],'s':RR[1],'t':RR[2],
          'Dr':Dr,'DF_r':12*qflux(RR[0]),'DF_s':12*qflux(RR[1]),'DF_t':12*qflux(RR[2]),
          'Dr_W':DWr,'Dr_DF':DFr,'DW_r':12*QW,'DDF_r':12*QDF}
    return data,info

if __name__=='__main__':
    data,info=fixtures(3)
    (ROOT/'certificates/free-jet-conventions.json').write_text(json.dumps(info,indent=2)+'\n')
    print('PASS',info['checks'])
