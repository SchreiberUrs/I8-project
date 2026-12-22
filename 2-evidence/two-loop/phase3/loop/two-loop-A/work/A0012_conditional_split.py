"""Exact CS / rigid C<-psi / Pauli bubble and the remaining full theta Gaussian.
Here all ten external fields are on the third line. k+l+q=0, with q the long
line. At fixed proper times, k= -b*q/(a+b)+K. The left CS wedge is q wedge K.
Only the covariance of this K with the spin numerator or the right dC survives.
"""
from A0012_integer_jets import *
from A0012_endpoint_wick import raw_fields,ZERO
dual=G['dual']
@cache
def openT(i):
    return (rawN(unit(11,i))@mark().T).T.tocsr()
@cache
def openR(f):
    D,fi,u,v,w=pauli_templates();fm=np.asarray(M4,dtype=np.int64)[fi]
    hit=np.flatnonzero((fm&(1<<f))!=0);left=fm[hit]^(1<<f)
    row=np.asarray([IX3[int(i)] for i in left])*352+u[hit]
    # Put this C leg through its metric in openL; the right field index
    # is now in the same coordinate order as in the direct split pilot.
    sig=np.asarray([(-1)**((int(i)%(1<<f)).bit_count()) for i in left])
    return csr(row,v[hit],w[hit]*sig,(165*352,352))
@cache
def left_data():
    a,b,c,ds,sg=cs_vertex_templates()
    C=free()[0].tocsc()
    assert C.nnz==165
    return a,c,ds,sg,C.indices[b],C.data[b]
@cache
def openL(i,j):
    if i==j:return csr_matrix((165**2,165),dtype=np.int64)
    a,c,ds,sg,d,cm=left_data();idx=np.flatnonzero(ds==((1<<i)|(1<<j)))
    return csr(c[idx]*165+d[idx],a[idx],sg[idx]*cm[idx]*(1 if i<j else -1),(165**2,165))
def bubble_part(i,j,n,f):
    # Output indices are the start three-form and end vector-spinor of q.
    return (openL(i,j)@openT(n)).reshape((165,165*352)).tocsr()@openR(f)
@cache
def bubble(u,v):
    z=csr_matrix((165,352),dtype=np.int64)
    A=z.copy();B=z.copy()
    for i in range(11):
        if i!=u:
            A+=bubble_part(u,i,dual(i),v);B+=bubble_part(u,i,v,dual(i))
        if u!=v and i!=v:
            A+=bubble_part(v,i,dual(i),u);B+=bubble_part(v,i,u,dual(i))
    A.eliminate_zeros();B.eliminate_zeros()
    return A,B
def mixedB(q,v,a,b):
    ans=[csr_matrix((165,352),dtype=np.int64) for _ in range(3)]
    for i in range(11):
        for j in range(i,11):
            coeff=q[i]*q[j],q[i]*v[j]+v[i]*q[j],v[i]*v[j]
            if not any(coeff):continue
            A,B=bubble(i,j);T=-a*A+b*B
            for d,c in enumerate(coeff):
                if c:ans[d]+=int(c)*T
    return jets(*ans)
def uncontracted(path,k,l,row=0,ori=0,axis=0):
    # This evaluation checks the endpoint reshaping against the direct
    # tensor-word implementation for three unconstrained integer directions.
    hs,pol,ferm,S=raw_fields(1,row,ori,axis)
    q=scale(-1,add(k,l));u,spin,M=jet_chain(path,q,ZERO,False,jets(free()[0]),hs,pol,ferm,S,0)
    assert spin and u==q
    R=sum((x*openR(i) for i,x in enumerate(l) if x),csr_matrix((165*352,352),dtype=np.int64))
    T=sum((x*openT(i) for i,x in enumerate(k) if x),csr_matrix((165,352),dtype=np.int64))
    L=sum(((q[i]*k[j]-q[j]*k[i])*openL(i,j) for i in range(11) for j in range(i+1,11) if q[i]*k[j]!=q[j]*k[i]),csr_matrix((165**2,165),dtype=np.int64))
    return zpair(zt(M[0]),zm((L@T).reshape((165,165*352)).tocsr()@R))
def sample(path,alphas):
    paths=((-1,),(),path);hs0=inputs()[0]
    U,mu,K=means(paths,alphas,hs0);a,b=map(sum,alphas[:2]);q=scale(-1,add(*mu))
    hs,pol,ferm,S=raw_fields(U);directions=[]
    for i in range(5):
        for sign in (-1,1):directions.append((add(unit(11,i),scale(sign,unit(11,5+i))),sign))
    directions.append((unit(11,10),2))
    vals=[];times=[]
    for v,w in directions:
        t=perf_counter()
        end,spin,M=jet_chain(path,q,v,False,jets(free()[0]),hs,pol,ferm,S,2);assert spin and end==q
        z=ppair(pT(M),mixedB(q,v,a,b),2)
        vals.append(z);times.append(perf_counter()-t)
    exact=Q(sum(w*z for (v,w),z in zip(directions,vals)),8*(a+b)*U**20)
    return dict(alpha=alphas,U=U,a=a,b=b,q_mean_num=q,direction_seconds=times,
                directional_nonzero=sum(bool(x) for x in vals),conditional_Wick_Q=str(exact))
def main():
    from random import Random
    path=(1,0,4,2,5,3,6,8,7,9)
    if len(sys.argv)>1:path=tuple(map(int,sys.argv[1].split(',')))
    rng=Random(11701);k,l=[tuple(rng.randrange(-2,3) for _ in range(11)) for _ in range(2)]
    start=perf_counter()
    val=uncontracted(path,k,l)
    m,_=split_word(((-1,),(),path),(k,l));assert val%P==m
    snap=sample(path,((1,2),(2,),(1,2,1,2,1,2,1,3,2,1,2)))
    print(json.dumps(dict(path=path,uncontracted_Q=str(val),rank_lower_residue=m,
      fixed_proper_times=snap,elapsed_seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()

