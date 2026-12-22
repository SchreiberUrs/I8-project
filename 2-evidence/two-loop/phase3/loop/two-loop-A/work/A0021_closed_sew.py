"""Full CJS CS/Pauli/Maxwell theta-family integrand on a physical nine-field four-gravitino row."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import prod
from random import Random
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat,fmpz_mat
from A0012_physical_kernels import free,pauli_templates,dC,csr,csr_matrix,eye,kron,cs_vertex_templates,exterior,vec
from A0021_fixture import waves,dot
from A0021_metric_packet import tensor,dense
from A0021_pauli_volume import subs
from A0013_angular_transfer import controls

def shifted(k,p):
    return [k+sum((v for i,v in enumerate(p) if m>>i&1),start=0*k) for m in range(1<<len(p))]
def routings(ps):
    rng=Random(504)
    for _ in range(100):
        v=[np.array([rng.randrange(-3,4) for i in range(11)],np.int64) for j in range(2)];v.append(-sum(v))
        q=[shifted(k,p) for k,p in zip(v,(ps[5:],ps[:4],ps[4:5]))]
        if all(dot(z,z) for xs in q for z in xs):return q
    raise ValueError('no regular routing')
def zero(A):
    y=A.tocsr();y.eliminate_zeros();return y
def flag_check(V,k,actual):
    n=165;idx=[n//3,n//2];flat=fmpq_mat([[int(i==j) for j in idx] for i in range(n)])
    Z=fmpq_mat(n,2);cnt=0;mask=2**k-1
    def go(m,y):
        nonlocal Z,cnt
        if m==mask:Z+=y;cnt+=1;return
        for u in subs(mask^m):
            if (m,u) in V:go(m|u,V[m,u]*y)
    go(0,flat);assert actual*flat==Z
    return cnt
def form(q,hs):
    if len(hs)>4:raise ValueError
    C=free()[0];n=len(hs);M={m:tensor(m,hs+[hs[0]*0]*(4-n)) for m in range(1,2**n)}
    G=[fmpq_mat(np.eye(165,dtype=np.int64).tolist())];edges={}
    for s in range(1,2**n):
        out=fmpq_mat(165,165)
        for b in subs(s):
            if not b:continue
            j=s^b;H,d=M[b];A=zero(C@dC(q[s]).T@H@dC(q[j]))
            if not A.nnz:continue
            Y=-fmpq_mat(dense(A))/(d*dot(q[s],q[s]));out+=Y*G[j];edges[j,b]=Y
        G.append(out)
    cnt=flag_check(edges,n,G[-1]);return G[-1]*fmpq_mat(dense(C))/dot(q[0],q[0]),len(edges),cnt
def spin(q,ps):
    C,g,S,lower=free();_,f,a,b,v=pauli_templates();Id=eye(11,format='csr',dtype=np.int64)
    mixed=[zero(csr(f,b,w[a]*v,(330,352))) for w in ps]
    G=[fmpq_mat(np.eye(165,dtype=np.int64).tolist())];edges={}
    for s in range(1,16):
        odd=s.bit_count()%2;Z=fmpq_mat(352 if odd else 165,165)
        if odd:
            sl=sum((int(z)*j for z,j in zip(q[s],g) if z),start=csr_matrix((32,32),dtype=np.int64))
            P=S@kron(Id,sl,format='csr')@S@lower
        else:P=C
        den=dot(q[s],q[s])*(81 if odd else 1)
        for i in range(4):
            b=1<<i
            if not s&b:continue
            j=s^b;f=dC(q[j] if odd else -q[s]).T@mixed[i];A=zero(P@(f.T if odd else f))
            sign=(-1)**((j>>(i+1)).bit_count())
            Y=sign*fmpq_mat(dense(A))/den;Z+=Y*G[j];edges[j,b]=Y
        G.append(Z)
    cnt=flag_check(edges,4,G[-1]);return G[-1]*fmpq_mat(dense(C))/dot(q[0],q[0]),len(edges),cnt
def endpoints(a,b):
    i,j,k,d,sg=cs_vertex_templates();h=exterior(vec(a),vec(b));w=np.zeros(2048,np.int64)
    for m,z in h.items():w[m]=int(z)
    # Output rows are path 2, columns contain the two remaining ordered form indices.
    return zero(csr(k,i*165+j,sg*w[d],(165,165**2)))
def sew(L,R,X,Y,Z):
    # Two full external 3-form tensors. All spin, form and longitudinal internal components are retained.
    A,a=X.numer_denom();B,b=Y.numer_denom();C,c=Z.numer_denom()
    q=C.tolist();bound=max(abs(int(v)) for row in q for v in row)*int(abs(L.data).max())*165
    assert bound<2**62
    W=csr_matrix(np.array(q,dtype=np.int64))@L
    total=0;nonzero=0;per=[]
    B=B.transpose()
    for i in range(165):
        if i%32==0:controls()
        r=R.getrow(i);w=W.getrow(i)
        if not r.nnz or not w.nnz:per.append(0);continue
        d=fmpz_mat(w.toarray().reshape(165,165).tolist())
        f=A*d*B;v=sum(int(v)*int(f[int(j)//165,int(j)%165]) for j,v in zip(r.indices,r.data))
        total+=v;nonzero+=bool(v);per.append(v)
    return Q(total,int(a*b*c)),nonzero,sha256(str(per).encode()).hexdigest()
def main():
    controls();st=perf_counter();f,p,hs,ps=waves(rank=8);q=routings(p)
    A,a,af=spin(q[0],ps);t0=perf_counter()
    B,b,bf=form(q[1],hs[:4]);C,c,cf=form(q[2],hs[4:]);t1=perf_counter()
    assert not np.any(sum(z[0] for z in q)) and not np.any(sum(z[-1] for z in q))
    L=endpoints(q[0][0],q[1][0]);R=endpoints(q[0][-1],q[1][-1]);v,nz,sig=sew(L,R,A,B,C)
    # Independently reverse both index contractions and the entire placement of the sparse CS endpoint.
    w,nzr,sigr=sew(R,L,A.transpose(),B.transpose(),C.transpose());assert v==w and v
    print(json.dumps(dict(rank=8,full_ordinary_graph_family='Two CJS cubic CS ends. A single alternating C/RS path carries all four external gravitini in every Grassmann-signed order, using the complete mixed Pauli Hessian. A second C path carries the four fixed metric waves in all ordered set partitions of the complete Maxwell Hessian. The third C path carries the complete one-metric Maxwell vertex on the fifth graviton.',
        first_loop_momenta=[z[0].tolist() for z in q],last_loop_momenta=[z[-1].tolist() for z in q],
        internal_masses_by_path=[[dot(x,x) for x in z] for z in q],compiled_updates=[a,b,c],literal_nonzero_ordered_flags=[af,bf,cf],
        summed_oriented_routings=af*bf*cf,CS_support=[L.nnz,R.nnz],nonzero_slices=[nz,nzr],ordered_final_slice_hashes=[sig,sigr],
        exact_stripped_integrand=str(v),reverse_full_contraction=str(w),spin_path_seconds=t0-st,metric_paths_seconds=t1-t0,
        both_closed_sews_seconds=perf_counter()-t1,seconds=perf_counter()-st,
        normalization='Free form unit, full 1/81 RS numerator, unscaled alternating Pauli tensor of A12 and unit exterior CS endpoints. Common CJS coupling and parent graph factors stripped. This is a finite rational integrand at two routed momenta, before the UV integrations.'),indent=2))
if __name__=='__main__':main()

