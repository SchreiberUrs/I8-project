"""Fixed rational hard-form cuts valid as polynomial identities in every routing component."""
from time import perf_counter
from hashlib import sha256
import json
import numpy as np
from A0022_hard_flux import *
def maxsource(f):
    rows=[]
    for i,j in HIDX:
        h=np.zeros((11,11),np.int64);h[i,j]=h[j,i]=1;X=h@eta
        rows.append(metric4(np.trace(X)*f-2*apply(X,f)))
    return np.stack(rows)
def span(vs):
    # A pivot basis of the common column space. The small left inverse is used only on constant external tensors.
    big=Q(np.concatenate(vs,axis=1));cols=independent_rows(big.transpose());U=fmpq_mat([[big[i,j] for j in cols] for i in range(big.nrows())])
    rows=independent_rows(U);L=fmpq_mat([[U[i,j] for j in range(U.ncols())] for i in rows]).inv()
    return U,rows,L
def one(p,axes):
    f=basis_form(p,axes);a=array(f);R=maxsource(a);Vs=[];cs0=[];hm=[]
    for u in ID:
        m=R@dC(u).toarray();c=cs(f,u)
        z=np.block([[np.zeros((66,66),np.int64),m],[m.T,c]])
        assert np.array_equal(c,-c.T);Vs.append(z);cs0.append(c);hm.append(m)
    u,iu,lu=span(Vs);v,iv,lv=span([z.T for z in Vs]);assert u.ncols()==v.ncols()
    ds=[]
    for A in Vs:
        j=lu*Q(A[np.ix_(iu,iv)])*lv.transpose()
        assert u*j*v.transpose()==Q(A);ds.append(j)
    rng=np.random.default_rng(22023);k=rng.integers(-4,5,11,dtype=np.int64);full=Q(sum(int(x)*z for x,z in zip(k,Vs)))
    small=sum((int(x)*z for x,z in zip(k,ds)),start=ds[0]*0)
    assert u*small*v.transpose()==full
    # Every generic pair of a nondegenerate routing and an isotropic four-plane with nonzero
    # contraction is parabolically equivalent to one Witt normal form, up to the two scalings.
    canon=[]
    for j in (0,1,2,3,4):
        xx=ID[dual[next(i for i,b in enumerate(p) if b)]]+j*p
        M=R@dC(xx).toarray();C=cs(f,xx);A=Q(np.block([[np.zeros((66,66),np.int64),M],[M.T,C]]))
        canon.append([dot(xx,xx),Q(M).rank(),Q(C).rank(),A.rank()])
    return dict(momentum=p.tolist(),axes=axes,bosonic_symbol_dimensions=[231,231],fixed_row_and_column_ranks=[u.ncols(),v.ncols()],
        maxwell_H_source_rank=Q(R).rank(),CS_common_rank=span(cs0)[0].ncols(),HC_form_common_rank=span([x.T for x in hm])[0].ncols(),
        exact_integer_matrices_checked=11,all_routing_values_certified=True,intersection_check=canon,
        value_routing=k.tolist(),value_rank=small.rank(),reduced_symbol_nonzeros=[sum(bool(v) for v in x.entries()) for x in ds])
def main():
    st=perf_counter();controls();items=[]
    for rank,ps in [(3,point(9,128)[0]),(4,mom()[1])]:
        for p,axes in zip(ps[:2],[(2,3,4),(7,8,9)]):
            z=one(p,axes);z['rank']=rank;items.append(z)
    print(json.dumps(dict(cases=items,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

