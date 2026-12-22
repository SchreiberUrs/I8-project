"""Characteristic-zero pure-spinor-chart calculation for the (1,7) source.
Split signature (6,5) gives real integer gamma matrices; all row operations
use fractions.Fraction. No floating point or modular certificates.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json, time
import numpy as np
D=11;N=32
eta=np.array([1 if a%2==0 else -1 for a in range(10)]+[1],dtype=np.int64)
pairs=list(combinations(range(D),2));fours=list(combinations(range(D),4))
pid={ij:j for j,ij in enumerate(pairs)}
def sign(seq):return (-1)**sum(a>b for j,a in enumerate(seq) for b in seq[j+1:])
def gm(seq):
    out=np.zeros((N,N),dtype=np.int64)
    for col in range(N):
        m=col;z=1
        for a in reversed(seq):
            if a==10:z*=(-1)**m.bit_count();continue
            k=a//2;z*=(-1)**(m&((1<<k)-1)).bit_count()
            if a%2 and m>>k&1:z=-z
            m^=1<<k
        out[m,col]=z
    return out
G=[gm((a,)) for a in range(D)];CC=gm((1,3,5,7,9))
assert all(np.array_equal(G[a]@G[b]+G[b]@G[a],
           2*eta[a]*np.eye(N,dtype=np.int64) if a==b else np.zeros((N,N),dtype=np.int64))
           for a in range(D) for b in range(D))
assert np.array_equal(CC.T,-CC)
assert all(np.array_equal((CC@g).T,CC@g) for g in G)
s=np.zeros(N,dtype=np.int64);s[0]=s[7]=1
def bi(seq):return 0 if len(set(seq))<len(seq) else int(s@CC@gm(seq)@s)
assert all(bi((a,))==0 for a in range(D))
g1=np.array([s@CC@g for g in G]);g2={ij:s@CC@gm(ij) for ij in pairs}
def putrho(row,a,b,spinrow,scale=1):
    if a==b:return
    j=pid[tuple(sorted((a,b)))];row[j*N:(j+1)*N]+=scale*(1 if a<b else -1)*spinrow
T=np.zeros((D*N,len(pairs)*N),dtype=np.int64)
for j,(a,b) in enumerate(pairs):
    T[a*N:(a+1)*N,j*N:(j+1)*N]=eta[b]*G[b]
    T[b*N:(b+1)*N,j*N:(j+1)*N]=-eta[a]*G[a]
Q=np.zeros((len(fours),len(pairs)*N),dtype=np.int64)
for j,(a,b,c,d) in enumerate(fours):
    for i,k,l,m,sg in [(a,b,c,d,1),(a,c,b,d,-1),(a,d,b,c,1),(b,c,a,d,1),(b,d,a,c,-1),(c,d,a,b,1)]:
        putrho(Q[j],l,m,g2[(i,k)],2*sg)
RF=np.zeros((len(fours),D,D),dtype=np.int64)
DR=np.zeros((N,len(fours),D,D),dtype=np.int64)
for j,inds in enumerate(fours):
    for a,b in pairs:
        z=0
        dz=np.zeros(N,dtype=np.int64)
        if a in inds and b in inds:
            rem=tuple(x for x in inds if x not in (a,b))
            z=2*sign((a,b)+rem)*int(np.prod(eta[list(rem)]))*bi(rem)
            dz=4*sign((a,b)+rem)*int(np.prod(eta[list(rem)]))*(CC@gm(rem)@s)
        elif a not in inds and b not in inds:
            z=int(np.prod(eta[list(inds)]))*bi((a,b)+inds)
            dz=2*int(np.prod(eta[list(inds)]))*(CC@gm((a,b)+inds)@s)
        RF[j,a,b]=eta[a]*z;RF[j,b,a]=-eta[b]*z
        DR[:,j,a,b]=eta[a]*dz;DR[:,j,b,a]=-eta[b]*dz
Rmap=np.array([RF[:,a,b] for a,b in pairs])
JV=2*g1.T*eta

def sparse(row):return {j:F(int(x) if isinstance(x,np.integer) else x) for j,x in enumerate(row) if x}
def submul(row,base,k):
    for j,v in base.items():
        x=row.get(j,0)-k*v
        if x:row[j]=x
        elif j in row:del row[j]
def reduce(row,basis,track=False):
    row=dict(row);coeff={}
    for p,(b,origin) in sorted(basis.items()):
        if p in row:
            x=row[p];submul(row,b,x)
            if track:
                for j,v in origin.items():
                    z=coeff.get(j,0)+x*v
                    if z:coeff[j]=z
                    elif j in coeff:del coeff[j]
    return row,coeff
def basis_rows(rows,origin_start=0,basis=None):
    if basis is None:basis={}
    for j,r in enumerate(rows):
        v,coef=reduce(sparse(r),basis,True)
        if not v:continue
        p=min(v);x=v[p];origin={origin_start+j:F(1)}
        submul(origin,coef,F(1))
        basis[p]=({k:z/x for k,z in v.items()},{k:z/x for k,z in origin.items()})
    return basis
def nullspace(rows,ncols):
    bs=basis_rows(rows);out=[]
    for free in range(ncols):
        if free in bs:continue
        v={free:F(1)}
        for p,(row,_) in sorted(bs.items(),reverse=True):
            x=-sum(z*v.get(j,0) for j,z in row.items() if j!=p)
            if x:v[p]=x
        out.append(v)
    return out
def lower_matrix_from_coords(v):
    M=np.zeros((D,D),dtype=object)
    for j,z in v.items():
        a,b=pairs[j];M[a,b]=int(eta[a])*z;M[b,a]=-int(eta[b])*z
    return M
def source_from_L(L):
    B=np.zeros((D,len(pairs)*N),dtype=object)
    for e in range(D):
        for a,b in pairs:
            z=2*int(eta[a])*L[b,a]
            if not z:continue
            putrho(B[e],a,b,g1[e],z)
            putrho(B[e],b,e,g1[a],-z)
            putrho(B[e],a,e,g1[b],z)
    return B
def spfrac(row):return {j:F(x) for j,x in enumerate(row) if x}

if __name__=='__main__':
    start=time.time()
    tb=basis_rows(T); print('exact trace rank',len(tb),flush=True)
    combined=dict(tb);basis_rows(Q,len(T),combined)
    print('exact combined rank',len(combined),'seconds',time.time()-start,flush=True)
    rb=basis_rows(Rmap)
    RFQ=Rmap@Q
    assert all(not reduce(sparse(row),tb)[0] for row in RFQ)
    assert len(rb)==29 and len(combined)-len(tb)==301
    print('exact Rhat Q vanishing modulo trace; rank29 + rank301 =330',flush=True)

    # N=span(e6-e7,e8-e9); W indices 0..5,10. The cubic matrix
    # L=4 Rhat^3-tr(Rhat^2) Rhat kills N and is trace-orthogonal to g2(W).
    W=[0,1,2,3,4,5,10]
    Wpairs=list(combinations(W,2))
    assert not np.any(RF[:,:,6]-RF[:,:,7])
    assert not np.any(RF[:,:,8]-RF[:,:,9])
    for R in RF:
        action=sum((int(eta[b])*R[a,b]*(gm((a,b))@s) for a,b in Wpairs),np.zeros(N,dtype=np.int64))
        assert not np.any(action)
    wc=basis_rows(np.array([[RF[j,a,b] for a,b in Wpairs] for j in range(len(fours))]))
    assert len(wc)==14
    g2=[]
    for row,_ in wc.values():
        M=np.zeros((D,D),dtype=object)
        for j,z in row.items():
            a,b=Wpairs[j];M[a,b]=z;M[b,a]=-int(eta[a]*eta[b])*z
        g2.append(M)
    elementary=[lower_matrix_from_coords({j:F(1)}) for j in range(len(pairs))]
    constraints=[]
    for a,b in [(6,7),(8,9)]:
        for k in range(D):constraints.append([M[k,a]-M[k,b] for M in elementary])
    for A in g2:constraints.append([sum(M[i,j]*A[j,i] for i,j in pairs)*2 for M in elementary])
    # Pairwise factor2 is legitimate: both matrices are eta-skew.
    lspace=nullspace(constraints,len(pairs))
    assert len(lspace)==22
    print('admissible cubic-gradient matrix space dimension',len(lspace),flush=True)
    failures=[];qcoeff=[];tcoeff=[];compatibility=[]
    for j,v in enumerate(lspace):
        L=lower_matrix_from_coords(v);B=source_from_L(L);rows=[];trows=[]
        for a,row in enumerate(B):
            residual,coeff=reduce(spfrac(row),combined,True)
            if residual:failures.append((j,a,len(residual)))
            rows.append({str(k-len(T)):str(z) for k,z in coeff.items() if k>=len(T)})
            trows.append({str(k):str(z) for k,z in coeff.items() if k<len(T)})
            # Independently reconstruct the original row, not just its remainder.
            reconstructed={}
            for k,z in coeff.items():
                original=T[k] if k<len(T) else Q[k-len(T)]
                submul(reconstructed,sparse(original),-z)
            assert reconstructed==spfrac(row)
        qcoeff.append(rows)
        tcoeff.append(trows)
        assert all(F(x).denominator==1 for x in L.flat)
        Li=np.array(L,dtype=np.int64);Bi=np.array(B,dtype=np.int64)
        # The first spinor jet of Xhat is tr(L d_s Rhat).
        GM=np.einsum('ab,kjba->kj',Li,DR)
        residual=GM@Q+6*JV@Bi
        ok=all(not reduce(sparse(row),tb)[0] for row in residual)
        compatibility.append(ok)
    print('factorization failures',failures[:10], 'count',len(failures),flush=True)
    assert not failures and all(compatibility)
    jbasis=basis_rows(JV.T)
    assert len(jbasis)==9
    # A normal-compatible chart representative. Here source coefficients are
    # written with odd coefficients on the left, so Q Khat = -6 Bhat.
    samples=[];rng=np.random.default_rng(20261031)
    free_indices=[max(v) for v in lspace]
    for trial in range(4):
        flux=rng.integers(-2,3,len(fours),dtype=np.int64)
        R=np.einsum('j,jab->ab',flux,RF);R2=R@R
        L=4*(R2@R)-int(np.trace(R2))*R
        lcoords=[int(eta[pairs[j][0]])*int(L[pairs[j]]) for j in free_indices]
        reconstructed=sum((z*lower_matrix_from_coords(v) for z,v in zip(lcoords,lspace)),np.zeros((D,D),dtype=object))
        assert np.array_equal(reconstructed,L)
        A=np.zeros((D,len(fours)),dtype=object)
        for z,rows in zip(lcoords,qcoeff):
            for a,row in enumerate(rows):
                for j,x in row.items():A[a,int(j)]+=z*F(x)
        K=-6*(A@flux)
        gradient=np.einsum('ab,kjba,j->k',L,DR,flux)
        assert not reduce(sparse(gradient),jbasis)[0]
        delta=JV@K-gradient
        rem,correction=reduce(spfrac(delta),jbasis,True)
        assert not rem
        Kcorrected=K.copy()
        for a,z in correction.items():Kcorrected[a]-=z
        assert np.array_equal(JV@Kcorrected,gradient)
        samples.append({'trial':trial,'normal_gradient_nonzero':bool(np.any(gradient)),
                        'normal_equation_solved':True,
                        'Khat':list(map(str,Kcorrected))})
    report={'status':'PASS' if not failures else 'FAIL','arithmetic':'exact rational characteristic zero',
            'signature':list(map(int,eta)),'pure_spinor':'vacuum + e123',
            'trace_rank':len(tb),'combined_trace_QF_rank':len(combined),
            'Rhat_rank':len(rb),'QF_rank_on_gamma_traceless_rho':len(combined)-len(tb),
            'Rhat_QF_zero_mod_trace':True,'g2_quotient_rank':len(g2),
            'admissible_L_dimension':len(lspace),'factorization_tests':len(lspace)*D,
            'source_factorizations_reconstructed_exactly':True,
            'normal_jet_compatibility_checks':compatibility,
            'Clifford_and_curvature_image_linear_identities':True,
            'pure_spinor_normal_Jacobian_rank':len(jbasis),
            'normal_compatible_chart_examples':samples,
            'failures':failures,'seconds':time.time()-start,
            'scope':'Pure-spinor-chart source factorization; does not prove global polynomial superspace descent.'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    cert={'basis_L_lower_pair_coordinates':[{str(j):str(z) for j,z in v.items()} for v in lspace],
          'source_factorization_Q_coefficients':qcoeff,
          'source_factorization_trace_coefficients':tcoeff,
          'pair_order':pairs,'four_form_order':fours}
    Path(__file__).with_name('secondary-exact-chart-certificate.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    print(json.dumps(report,indent=2))
