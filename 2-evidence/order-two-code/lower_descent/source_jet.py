"""Exact bosonic classical jets for the next source-identity tests.

All displayed arrays are integer multiples of the physical tensors.
No independent Weyl or homogeneous gradient is needed: their contributions
to the nineteen-term candidate have already been checked to vanish.
"""
import secondary_exact as e
import numpy as np
from itertools import permutations,combinations
from fractions import Fraction as Fr

triples=list(combinations(range(11),3))
Hbasis=np.zeros((330,11,32,32),dtype=np.int64)
for j,I in enumerate(e.fours):
    for a in range(11):
        if a in I:
            rem=tuple(x for x in I if x!=a)
            Hbasis[j,a]=2*e.sign((a,)+rem)*int(np.prod(e.eta[list(rem)]))*e.gm(rem)
        else:Hbasis[j,a]=-int(np.prod(e.eta[list(I)]))*e.gm((a,)+I)

def flux_array(ff):
    out=np.zeros((11,)*4,dtype=np.int64)
    for j in np.flatnonzero(ff):
        I=e.fours[j]
        for seq in permutations(I):out[seq]=e.sign(seq)*int(ff[j])
    return out

def flux_square_dual(ff):
    """Covariant three-form J0=* (F wedge F), with eps_01...10=+1."""
    result=np.zeros(len(triples),dtype=np.int64);tid={I:j for j,I in enumerate(triples)}
    nz=list(np.flatnonzero(ff))
    for ii,j in enumerate(nz):
        I=e.fours[j]
        for k in nz[ii+1:]:
            K=e.fours[k]
            if set(I)&set(K):continue
            rem=tuple(a for a in range(11) if a not in I+K)
            result[tid[rem]]+=2*int(ff[j])*int(ff[k])*e.sign(rem+I+K)*int(np.prod(e.eta[list(I+K)]))
    return result

def divergence_gradient(J):
    """Return 8*grad F with div(grad F)=J and dF=0."""
    jj=np.zeros((11,)*3,dtype=np.int64)
    for I,z in zip(triples,J):
        if z:
            for seq in permutations(I):jj[seq]=e.sign(seq)*int(z)
    result=np.zeros((11,330),dtype=np.int64)
    for j,I in enumerate(e.fours):
        for pos,a in enumerate(I):result[a,j]=(-1)**pos*int(e.eta[a])*jj[I[:pos]+I[pos+1:]]
    return result

def matrices(ff, maxwell_coefficient=Fr(0)):
    """Return 17280 times Qrho_ab matrix. Maxwell coefficient sets J=c*(*FF)."""
    fa=flux_array(ff)
    H=np.einsum('j,jast->ast',ff,Hbasis,optimize=True)
    TT=np.einsum('acdf,bcdf,c,d,f->ab',fa,fa,e.eta,e.eta,e.eta,optimize=True)
    f2=sum(int(e.eta[a]*TT[a,a]) for a in range(11))
    # Ricci=(12 TT - eta F2)/144; scalar=F2/144.
    # Schouten = (80 TT - 7 eta F2)/8640.
    SS=80*TT-7*np.diag(e.eta*f2)
    out=np.zeros((11,11,32,32),dtype=np.int64)
    for a,b in e.pairs:
        M=120*(H[a]@H[b]-H[b]@H[a])
        for c,d in e.pairs:
            R=(int(e.eta[a])*SS[b,d] if a==c else 0)-(int(e.eta[a])*SS[b,c] if a==d else 0)-(int(e.eta[b])*SS[a,d] if b==c else 0)+(int(e.eta[b])*SS[a,c] if b==d else 0)
            if R:M+=int(R*e.eta[c]*e.eta[d])*e.gm((c,d))
        out[a,b]=M;out[b,a]=-M
    if maxwell_coefficient:
        # gradient=(delta J0)/8 and Qrho_gradient=-(dH12)/12.
        dF8=divergence_gradient(flux_square_dual(ff))
        dH=np.einsum('aj,jbst->abst',dF8,Hbasis,optimize=True)
        factor=180*maxwell_coefficient
        assert factor.denominator==1
        out+=int(factor)*(-dH+dH.swapaxes(0,1))
    return out

def gamma_trace(M):
    return np.array([sum((int(e.eta[b])*e.G[b]@M[a,b] for b in range(11)),np.zeros((32,32),dtype=np.int64)) for a in range(11)])

if __name__=='__main__':
    import json,time
    ff=np.zeros(330,dtype=np.int64)
    for I in [(0,1,2,3),(4,5,6,7)]:ff[e.fours.index(I)]=1
    t0=gamma_trace(matrices(ff));t1=gamma_trace(matrices(ff,Fr(1)))-t0
    coords=np.argwhere(t1);index=tuple(coords[0]);c=-Fr(int(t0[index]),int(t1[index]))
    print('Maxwell coefficient',c,'nonzero',np.count_nonzero(t0),flush=True)
    assert np.array_equal(t0*c.denominator+t1*c.numerator,np.zeros_like(t0))
    checks=[]
    for seed in [10,20,30]:
        rng=np.random.default_rng(seed);ff=np.zeros(330,dtype=np.int64)
        ff[rng.choice(330,12,replace=False)]=rng.choice([-1,1],12)
        t=gamma_trace(matrices(ff,c));assert not np.any(t)
        checks.append({'seed':seed,'full_matrix_gamma_trace_zero':True,'FF_nonzero':bool(np.any(flux_square_dual(ff)))})
    report={'status':'PASS','denominator':17280,'maxwell_coefficient':str(c),'checks':checks}
    from pathlib import Path
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
