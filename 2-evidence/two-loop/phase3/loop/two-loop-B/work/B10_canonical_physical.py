"""Integer Lorentz conjugacy of the complete neutral metric/form and gravitino generators and their angular supports."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,combinations_with_replacement
from math import comb,gcd,lcm
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_fixture import W,fixture,operator,ch,ff,boson,pmat,rawN,slash,dot,np
from B10_neutral_transport import H,M3,dual
from B10_neutral_inverse import bidegrees
from B10_canonical_fp import U,V,add,mul,frame
from scipy.sparse import block_diag,csr_matrix,kron

def vector_frame(k):
    b=dot(k,U);axis=dot(k,V)
    x=tuple(z if i not in (4,9) else 0 for i,z in enumerate(k))
    y=tuple(Q(-v,b) for v in x);s=dot(y,y)
    cols=[]
    for a in range(11):
        e=tuple(int(a==i) for i in range(11))
        r=add(e,mul(dot(e,U),y),mul(-dot(e,y)-s*dot(e,U)/2,U))
        rr=list(r);rr[9]*=b;rr[4]=Q(rr[4],b);cols.append(rr)
    g=lcm(*(Q(z).denominator for c in cols for z in c))
    M=np.array([[int(g*cols[j][i]) for j in range(11)] for i in range(11)],dtype=np.int64)
    return M,g
def minor3(z):
    a,b,c=z[0];d,e,f=z[1];g,h,i=z[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def tensor_frame(k):
    M,g=vector_frame(k)
    A=np.zeros((66,66),dtype=np.int64)
    for col,(a,b) in enumerate(H):
        for row,(i,j) in enumerate(H):
            A[row,col]=g*(M[i,a]*M[j,b]+int(a!=b)*M[i,b]*M[j,a])
    threes=[tuple(i for i in range(11) if mask>>i&1) for mask in M3]
    C=np.zeros((165,165),dtype=np.int64)
    for col,source in enumerate(threes):
        live=[i for i in range(11) if any(M[i,j] for j in source)]
        for target in combinations(live,3):
            C[threes.index(target),col]=minor3([[M[i,j] for j in source] for i in target])
    B=block_diag((csr_matrix(A),csr_matrix(C)),format='csr')
    S=kron(csr_matrix(M),frame(k),format='csr')
    return B,S,M,g
def safe(A,B):
    a=int(max(abs(A.data),default=0));b=int(max(abs(B.data),default=0))
    assert a*b*A.shape[1]<2**62,(a,b,A.shape)
    z=A@B;z.eliminate_zeros();return z
def equal(A,B):
    z=A-B;z.eliminate_zeros();assert not z.nnz,(A.shape,z.nnz)
def normtuple(r,d,width,space):
    if r==0:return int(d==0)
    if d<r:return 0
    l=min(r,4)
    return sum(comb(d-r-q+l-1,l-1) for a in range(min(r,width//2)+1)
              for q in range(min(r-a,width-2*a,d-r)+1)
              if any((k-r+q,t-4*a-2*q-4*j) in space for k,t in space for j in range(1+r-a-q)))
def main():
    t=perf_counter();hs,F=fixture();count=[0]*5
    for k in [(2,-1,3,2,1,1,2,3,4,1,5),(-4,2,1,6,4,2,4,8,-2,3,2)]:
        b=dot(k,U);B,S,M,g=tensor_frame(k)
        canonical=add(V,mul(Q(dot(k,k),2),U))
        # The two test directions have integral linear combinations after separately
        # clearing any half from the v+a*u coefficient.
        wu=tuple(int(2*x) for x in canonical)
        assert tuple(M@np.array(k,dtype=np.int64))==tuple(int(x*g) for x in canonical)
        assert all(tuple(M@np.array(h,dtype=np.int64))==mul(g,add(h,mul(dot(k,h),U))) for h in hs)
        for i,f in enumerate(F):
            nn=pmat(f)
            for w,qq,den in [(k,wu,2)]+[(h,add(h,mul(dot(k,h),U)),1) for h in hs[:4]]:
                M1=boson(f,w);M2=boson(f,qq)
                equal(den*safe(B,M1),b*safe(M2,B));count[0]+=1
                equal(den*safe(B,ch(M1)),b*safe(ch(M2),B));count[1]+=1
                equal(den*safe(S,safe(rawN(w),nn)),b*safe(safe(rawN(qq),nn),S));count[2]+=1
            equal(safe(B,ff(f,f)),b*b*safe(ff(f,f),B));count[3]+=1
        for i,j in combinations(range(8),2):
            z=ff(F[i],F[j]);equal(safe(B,z),b*b*safe(z,B));count[4]+=1
    weights=bidegrees();shape={}
    for sp,cap in [('boson',5),('RS',5),('FP',2)]:
        space=set(weights[sp]);width=(max(f for k,f in space)-min(f for k,f in space))//2
        shape[sp]=[[normtuple(r,d,width,space) for d in range(21)] for r in range(cap+1)]
        print(sp,width,[max(x) for x in shape[sp]],flush=True)
    dst=W/'B10-canonical-physical.json'
    src=(Path(__file__),W/'B10-canonical-fp.json',W/'B10-neutral-inverse.json',W/'B10-ray-parametrix.json',W/'B10_neutral_transport.py')
    dst.write_text(json.dumps(dict(complete_fibre_matrix_equalities=count,coordinates='a=k^2/2 and ell_i=k.h_i on the hard four-space; original d=k_S^2 retained',
      canonical_shapes_through_radial_20=shape,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(count,round(perf_counter()-t,3),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

