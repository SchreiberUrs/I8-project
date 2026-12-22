"""A single signed contraction of all 56^4 physical rank-eight spinor products at one momentum site."""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import combinations
from math import gcd,lcm
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat,fmpz_mat
from A0021_fixture import waves,eta,dot,dual,sources
from A0012_physical_kernels import free,dC,pauli_templates,csr_matrix
from scipy.sparse import bmat,eye,kron
from A0013_angular_transfer import controls
from A0019_primitive_price import load

def physical(p,t):
    _,g,_,_=free();Id=eye(32,format='csr',dtype=np.int64)
    slash=sum((int(x)*G for x,G in zip(p,g) if x),start=csr_matrix((32,32),dtype=np.int64))
    # Solve on flat raised vector-spinor components. The second null reference fixes residual p epsilon.
    A=np.vstack((kron(eye(11,dtype=np.int64),slash).toarray(),bmat([g],format='csr').toarray(),
        np.hstack([int(z)*Id.toarray() for z in eta@p]),np.hstack([int(z)*Id.toarray() for z in eta@t])))
    assert dot(p,t)
    ix=[32*i+j for i in range(11) for j in range(32) if 2*(int(i==4)-int(i==9))+(1 if j<16 else -1)==-1]
    R,r=fmpq_mat(A[:,ix].tolist()).rref();piv=[next(j for j in range(len(ix)) if R[i,j]) for i in range(r)]
    xs=[j for j in range(len(ix)) if j not in piv];assert len(xs)==56
    T=np.zeros((352,56),np.int64);scale=[]
    for k,j in enumerate(xs):
        v=[Q(str(-R[i,j])) for i in range(r)];d=lcm(*(w.denominator for w in v))
        T[ix[j],k]=d
        for a,y in zip(piv,v):T[ix[a],k]=int(d*y)
        scale.append(d)
    assert not np.any(A@T)
    return T,np.array([ix[j] for j in xs]),scale
def columns(K,A,B):
    rows=[]
    # Exact sparse integer contractions, with an explicit 64-bit dot-product bound.
    mx=352**2*int(np.max(abs(A)))*int(np.max(abs(B)))*int(abs(K.data).max())
    if mx>=2**62:raise ArithmeticError('increase width of the endpoint contraction')
    for i in range(K.shape[0]):
        row=K.getrow(i).reshape((352,352)).tocsr()
        rows.append((A.T@(row@B)).reshape(-1))
    return np.stack(rows).T.copy()
def signed(inds):
    a,b,c,d=(np.asarray(a,dtype=np.int64) for a in inds)
    return ((17*a+13*b+23*c+31*d+(a+1)*(b+2)*(c+3)*(d+5))%29)-14
def main():
    controls();st=perf_counter();fi,ps,hs,src=waves(rank=8);base=[];sizes=[];axes=(8,1,0,3)
    for j,p in enumerate(ps[5:]):
        t=np.eye(11,dtype=np.int64)[axes[j]];A,ix,fac=physical(p,t)
        # Bring the historical on-shell polarization into this exact light-cone gauge. Use the
        # gauge-fixed vectors for the independent open-kernel check; this diagram sector can
        # itself depend on a pure-gauge addition.
        old=src[j].reshape(11,32);n=dot(p,t);new=n*old-np.outer(p,t@eta@old)
        x=fmpq_mat([[str(Q(int(v),d))] for v,d in zip(new.ravel()[ix],fac)])
        assert fmpq_mat(A.tolist())*x==fmpq_mat([[int(v)] for v in new.ravel()])
        base.append(A);sizes.append([len(ix),int(abs(A).max())])
    t0=perf_counter();n=np.eye(11,dtype=np.int64)[4];K=(dC(n).T@pauli_templates()[0]).tocsr();C=free()[0];pack={};dig=sha256()
    for i,j in combinations(range(4),2):
        controls();M=columns(K,base[i],base[j]);pack[i,j]=M
        dig.update(M.astype('<i8',copy=False).tobytes())
    t1=perf_counter();ct=56**2;vals={};two={};unit_checks=0
    for i,j in ((0,1),(0,2),(0,3)):
        k,l=sorted(set(range(4))-{i,j});L=pack[i,j];R=(C@pack[k,l].T).T;X=np.nonzero((L!=0).any(axis=0)&(R!=0).any(axis=0))[0]
        LL=L[:,X].copy();RR=R[:,X].copy()
        bound=int(abs(RR).max())*14*ct;assert bound<2**62
        agg=0;points=[];ab=np.arange(ct,dtype=np.int64);right={k:(ab//56)[None,:],l:(ab%56)[None,:]}
        for s in range(0,ct,64):
            ss=ab[s:s+64];ind=dict(right);ind[i]=(ss//56)[:,None];ind[j]=(ss%56)[:,None]
            Y=signed([ind[h] for h in range(4)])
            assert Y.shape==(len(ss),ct)
            U=Y@RR;V=LL[s:s+64]
            # Product sums are arbitrary precision. The dense signed weight matrix has
            # already been contracted once for the whole polarization family.
            agg+=sum(int(a)*int(b) for a,b in zip(U.ravel(),V.ravel()))
        # Reverse the contraction order after exactly collecting equal dual coefficients.
        # This checks the signed sum on all 56^4 products using only 29^2 residue pairs.
        modindex=(ab//56%29)*29+(ab%56%29);compressed=[]
        for mat in (LL,RR):
            bins=np.zeros((29**2,len(X)),dtype=np.int64);np.add.at(bins,modindex,mat);compressed.append(bins)
        a0=np.arange(29**2,dtype=np.int64);ind={i:(a0//29)[:,None],j:(a0%29)[:,None],k:(a0//29)[None,:],l:(a0%29)[None,:]}
        Y2=signed([ind[h] for h in range(4)]);assert int(abs(compressed[0]).max())*14*29**2<2**62
        Z2=Y2.T@compressed[0]
        assert sum(int(a)*int(b) for a,b in zip(Z2.ravel(),compressed[1].ravel()))==agg
        key=','.join(map(str,(i,j,k,l)));vals[key]=agg
        for nd in ((0,0,2,4),(13,12,21,31),(50,8,5,16),(13,13,13,13)):
            a=56*nd[i]+nd[j];b=56*nd[k]+nd[l];z=sum(int(x)*int(y) for x,y in zip(LL[a],RR[b]))
            rhs=sources([base[t][:,nd[t]] for t in range(4)],n)[i,j,k,l];assert z==rhs
            points.append(z);unit_checks+=1
        two[key]=dict(retained_form_components=len(X),left_nonzero=int(np.count_nonzero(L)),right_nonzero=int(np.count_nonzero(R)),
            dense_signed_sum=str(agg),individual_samples=list(map(str,points)),max_gather_bound=bound)
    t2=perf_counter();weighted={};test={}
    for s in ('spin-factors','spin-pair-factors'):
        data=load('A0021-'+s);zz=data['polarization_independent_coefficients']
        for name,table in zz.items():
            assert table.keys()==vals.keys();weighted[name]=str(sum(Q(cf)*vals[k] for k,cf in table.items()))
        # Independent contraction of a tensor-product dual. The open bank is multilinear and
        # each leg sum is itself one physical polarization.
    vectors=[np.array([((j+2)*(t+1))%7-3 for j in range(56)],np.int64) for t in range(4)]
    direct=sources([a@v for a,v in zip(base,vectors)],n)
    for a,b,c,d in direct:
        u=np.kron(vectors[a],vectors[b])@pack[a,b];v=np.kron(vectors[c],vectors[d])@pack[c,d]
        got=sum(int(x)*int(y) for x,y in zip(u,C@v));assert got==direct[a,b,c,d]
        test[str((a,b,c,d))]=str(got)
    assert any(Q(v) for v in weighted.values())
    print(json.dumps(dict(momentum_rank=8,normal_weight_each='-1/2',null_reference_coordinate_axes=axes,gauge_fixed_basis_dimensions_and_heights=sizes,
        physical_cartesian_products=56**4,Pauli_endpoint_matrices=6,full_open_kernel_sha256=dig.hexdigest(),pairings=two,
        arbitrary_dense_dual='((17a+13b+23c+31d+(a+1)(b+2)(c+3)(d+5)) mod 29)-14 on the four exact physical basis indices.',
        nonseparable_signed_residues=weighted,complete_dense_dual_reverse_contractions=3,independent_basis_tuple_checks=unit_checks,separable_direct_checks=test,
        basis_seconds=t0-st,open_endpoint_seconds=t1-t0,dense_dual_seconds=t2-t1,seconds=perf_counter()-st,
        scope='All 9,834,496 physical products belong to the same integral momentum tuple. Contractions cover the archived determinant-Pauli and stated principal kinetic buckets with their separate stripped prefactors.'),indent=2))
if __name__=='__main__':main()

