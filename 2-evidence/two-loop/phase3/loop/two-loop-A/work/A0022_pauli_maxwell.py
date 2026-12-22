"""Integrated complete four-edge Pauli--Maxwell--Pauli family on a physical mixed nine-field product."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import gcd,lcm,prod
from pathlib import Path
from time import perf_counter
import gzip,json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat,fmpz_mat
from A0022_all_normal import B as BWORK
from A0022_four_edge import coefficients,kernel
from A0022_hard_flux import ID
from A0021_fixture import eta,dual,dot
from A0021_pauli_volume import subs
from A0012_physical_kernels import csr_matrix
from A0013_angular_transfer import controls
from B19_pauli_sew import SIZE,C,SIDX,HIDX,rows,E2I,cp,cs,propagator
def fl(A):return fmpq_mat(A.tolist())
def integer(A):
    u,d=A.numer_denom();raw=u.tolist();m=max(abs(int(x)) for row in raw for x in row)
    assert m<2**53
    return np.array(raw,dtype=np.int64),int(d)
def basis(pos):
    M=np.zeros((len(pos),11,11),dtype=np.int64)
    for i,(a,b) in enumerate(pos):M[i,a,b]=M[i,b,a]=1
    return M
J=basis(HIDX)
def block(P,C,F):
    return np.block([[P,C],[F.T,np.zeros((4,4),np.int64)]])
def det_series(A,H,k):
    # Reconstruct the polynomial determinant from integer samples using forward differences in the Newton basis.
    n=A.shape[0];ds=[int(fmpz_mat((A+i*H).tolist()).det()) for i in range(n+1)];b=[Q(1)]+[Q(0)]*k;out=[Q(0)]*(k+1)
    for j in range(n+1):
        out=[x+ds[0]*v for x,v in zip(out,b)]
        if j==n:break
        b=[((b[i-1] if i else 0)-j*b[i])/(j+1) for i in range(k+1)];ds=[b-a for a,b in zip(ds,ds[1:])]
    return out
def verify(A,cv,cf,external,curves,fac):
    rng=np.random.default_rng(12204);examples=[]
    for mask in (0,1,2,3,4,5,7):
        b0,c0=rng.integers(-2,3,(2,66),dtype=np.int64);h=[np.tensordot(i,J,axes=1) for i in (b0,c0)]+[v for i,v in enumerate(external) if mask>>i&1]
        n=len(h);M=block(A,cv,cf);eta0=int(fmpz_mat(A.tolist()).det());result=Q()
        for use in range(1<<n):
            W=sum((v for i,v in enumerate(h) if use>>i&1),start=0*A)
            D=det_series(A,W,n);S=[Q(1)]
            for i in range(1,n+1):S.append((D[i]/eta0-sum(S[j]*S[i-j] for j in range(1,i)))/2)
            V0=det_series(M,block(W,0*cv,0*cf),n);V=[]
            for i in range(n+1):V.append(V0[i]/eta0-sum(S[j]*V[i-j] for j in range(1,i+1)))
            result+=(-1)**(n-use.bit_count())*V[n]
        contracted=sum(int(x)*int(y) for x,y in zip(b0,curves[mask]@c0))
        assert result==Q(contracted,fac),(mask,result,Q(contracted,fac))
        examples.append([mask,str(result)])
    return examples
def field_strength_hessian(p,hm):
    cv=eta@np.column_stack([p[0],ID[2],ID[3],ID[4]])
    cf=eta@np.column_stack([p[1],ID[7],ID[8],ID[9]])
    A=fl(eta);V,W=fl(cv),fl(cf);A0=V.transpose()*A*W;D0=Q(str(A0.det()));assert D0==dot(p[0],p[1])
    # d log D = tr(R dg) - tr(I dg)/2; R is the upper-left inverse of the 15x15 bordered Gram matrix.
    R0=A-A*W*A0.inv()*V.transpose()*A;assert R0==fmpq_mat([[v for v in row[:11]] for row in fl(block(eta,cf,cv)).inv().tolist()[:11]])
    h=[eta@v@eta for v in hm];fh=[fl(a) for a in h];Rs=[R0];Is=[A];D=[D0]
    def trace(A):return sum((A[i,i] for i in range(A.nrows())))
    for s in range(1,8):
        ix=[i for i in range(3) if s>>i&1];one=ix[0];m=s^(1<<one)
        Rs.append(-sum((R0*fh[i]*Rs[s^(1<<i)] for i in ix),start=0*A));Is.append(-sum((A*fh[i]*Is[s^(1<<i)] for i in ix),start=0*A))
        D.append(sum(D[t]*Q(str(trace((Rs[m^t]-Is[m^t]/2)*fh[one]))) for t in subs(m)))
    fr=[integer(x) for x in Rs+Is];scale=lcm(*(k for x,k in fr));X,Y=[[np.matmul(a*(scale//d),J) for a,d in v] for v in (fr[:8],fr[8:])]
    X,Y=np.stack(X),np.stack(Y)
    assert max(int(abs(X).max()),int(abs(Y).max()))**2*121*8*32<2**62
    T=2*np.trace(X,axis1=2,axis2=3)-np.trace(Y,axis1=2,axis2=3)
    def product(A,B):return A.reshape(66,121)@B.transpose(0,2,1).reshape(66,121).T
    log2=[sum((np.outer(T[t],T[s^t])-4*product(X[t],X[s^t])+2*product(Y[t],Y[s^t]) for t in subs(s)),start=np.zeros((66,66),np.int64)) for s in range(8)]
    ds=lcm(*(x.denominator for x in D));vals=[int(x*ds) for x in D]
    assert max(map(abs,vals))*max(int(abs(z).max()) for z in log2)*8<2**62
    curves=[sum(vals[t]*log2[s^t] for t in subs(s)) for s in range(8)];fac=4*scale**2*ds
    g=gcd(fac,*(gcd(*map(int,x.ravel())) for x in curves));fac//=g;curves=[a//g for a in curves];assert all(np.array_equal(x,x.T) for x in curves)
    return curves,fac,verify(eta,cv,cf,h,curves,fac)
def total_sparse(L,M,R):
    # All Cartesian fields are contracted. Split the column range to keep every native integer sum in bounds.
    ix=np.flatnonzero(np.any(L!=0,axis=0)&np.any(R!=0,axis=0));L,R=L[:,ix],R[:,ix]
    if not len(ix) or not np.any(M):return 0
    m=max(1,int(abs(L).max())*int(abs(R).max()));step=max(1,min(len(ix),(2**61-1)//m));assert m<2**62
    P=np.nonzero(M);v=0
    for j in range(0,len(ix),step):
        X=csr_matrix(L[:,j:j+step])@csr_matrix(R[:,j:j+step]).T
        Z=X.toarray();v+=sum(int(a)*int(b) for a,b in zip(M[P],Z[P]))
    return v
def main():
    controls();st=perf_counter();inp=json.loads((BWORK/'B19-pauli-inputs.json').read_bytes())['fixtures'][0]
    p=np.array(inp['momenta'],dtype=np.int64);u,v,z=ID[[4,9,10]]
    hs=[np.outer(u,u),np.outer(v,v),np.outer(u,v)+np.outer(v,u)-2*np.outer(z,z)]
    W,fac,ck=field_strength_hessian(p,hs);t0=perf_counter();h=propagator(np.eye(66,dtype=np.int64)[:,:,None])[:,:,0];assert np.array_equal(h,h.T)
    ww=[h@m@h for m in W]
    # Source is the full world-index Pauli tensor differentiated in both free metrics. B19 used four times each metric.
    masks=[E2I[tuple((s>>i)&1 for i in range(3))] for s in range(8)]
    with gzip.open(BWORK/'B19-pauli-endpoints-4-full.bin.gz','rb') as f:
        mats=[]
        for j in SIDX:
            raw=np.frombuffer(f.read(SIZE*8),dtype='<i8').reshape(2211,C,18)
            mats.append([raw[:,:,k].copy() for k in masks])
        assert not f.read(1)
    C0,valuation=kernel(coefficients());terms=[];raws=[];nzero=0
    def mass(ids):
        t=sum((p[i] for i in ids),start=0*p[0]);return dot(t,t)
    for t in range(3):
        controls();i,j=SIDX[t];k,l=SIDX[5-t];sg=(-1)**sum(a>b for n,a in enumerate((i,j,k,l)) for b in (i,j,k,l)[n+1:]);subtotal=Q()
        L=[a[rows].reshape(66,-1) for a in mats[t]]
        R=[]
        for a in mats[5-t]:
            s=a[rows][:,:,cp]*cs
            s=propagator(s.swapaxes(0,1)).swapaxes(0,1);R.append(s.reshape(66,-1))
        for A in range(8):
            for B in subs(7^A):
                S=7^A^B
                v=total_sparse(L[A],ww[S],R[B]);num=Q(sg*v,fac*18**3*4**(4+A.bit_count()+B.bit_count()))
                x=mass([0,1]+[i+2 for i in range(3) if S>>i&1])
                y=mass([5+i,5+j]+[a+2 for a in range(3) if A>>a&1]);z=mass([5+k,5+l]+[a+2 for a in range(3) if B>>a&1])
                # Free form line is l. Evaluation with l=u (the stored Pauli derivative) projects to half the axial harmonic.
                period=Q(valuation(x,y,z)[2],2*C0);value=num*period;subtotal+=value
                terms.append([t,A,B,S,x,y,z,str(num),str(period),str(value)]);nzero+=bool(value)
        raws.append(subtotal)
    assert sum(raws) and nzero and len(terms)==81
    print(json.dumps(dict(rank=4,fixture=inp['file'],external_species=['C+','C-','H+','H-','H0','S','S','S','S'],momenta=p.tolist(),
        family='All two-H/one-C Pauli endpoints, two free Cartesian lines H,C and one split H line. The single Maxwell stress Hessian on that line contains both hard external field strengths. Every partition of three external metrics over the three vertices, all four-spinor pairings and all inverse-frame and density terms at every vertex.',
        arbitrary_direction_actual_determinant_controls=ck,Maxwell_Hessian_nonzeros=[int(np.count_nonzero(a)) for a in W],
        nonzero_placements=nzero,total_placements=len(terms),signed_pair_residues=list(map(str,raws)),stripped_residue=str(sum(raws)),numerators_and_periods=terms,
        maxwell_with_replays_seconds=t0-st,seconds=perf_counter()-st,
        convention='Unit CJS blocks with both Pauli terms in the A12 normalization, density times the four-form Gram determinant at the Maxwell contact, three de Donder factors identity minus trace/9. Singled-out split graviton path. Common action constants, orientation sign of the chosen Hessian insertion convention and diagram symmetry factors stripped. 2*d/dnu on the overall pi/epsilon coefficient.'),indent=2))
if __name__=='__main__':main()
